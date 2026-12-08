library(ggplot2)
library(ggpubr)
library(dplyr)
library(cowplot)
library(brms)
library(patchwork)
library(posterior)

# All antibody inputs are already log-transformed. The neutralisation assay
# starts at 1:40 with threefold dilutions. Its reporting floor is one step lower.
LLOQ <- log2(40 / 3)
positive_cutoff <- log2(40)

# Read the two analysis datasets ----
data1 <- readxl::read_excel("training_data.xlsx")
data2 <- readxl::read_excel("validation_data.xlsx")

# Apply the same age bands and assay floor to both cohorts.
samples <- bind_rows(data1, data2) %>%
  select(source, kid, age, pre_F_IgG, Nt.adj)
samples <- samples %>%
  mutate(grp = cut(age, c(0, 5, 13, 65, Inf), right = FALSE, labels = 1:4),
         # Allow for rounding at the assay floor when reading Excel values.
         Nt_cens = if_else(abs(Nt.adj - LLOQ) < 1e-8, "left", "none"),
         Nt.adj = if_else(Nt_cens == "left", LLOQ, Nt.adj))
data1 <- filter(samples, source %in% c("MN", "CRS"))
data2 <- filter(samples, source %in% c("CH", "CRS24_25"))

# Set seed ----
set.seed(20250904)

# Fitting model ----
# The adult reference group affects the intercept. All ages share the IgG slope.
data1$age_effect <- relevel(data1$grp, ref = "3")
data2$age_effect <- relevel(data2$grp, ref = "3")
model <- brm(
  bf(Nt.adj | cens(Nt_cens) ~ pre_F_IgG + age_effect + (1 | kid)),
  data = data1,
  family = gaussian(),
  seed = 20250904, chains = 4, cores = 4, warmup = 2500, iter = 5000)

summary(model)

ragg::agg_tiff("Fig S3 Trace_Plot_add_model.tiff", width = 7, height = 5,
     units = "in", compression = "lzw", res = 600)

posterior <- as_draws(model)
b_pars <- grep("^b_", variables(posterior), value = TRUE)
posterior <- as_draws_array(posterior::subset_draws(posterior, variable = b_pars))
dimnames(posterior)[[3]] <- c("Intercept", "pre-F IgG",
                         "0-<5y", "5-12y", "65+y")

bayesplot::mcmc_dens(posterior, facet_args = list(ncol = 3), alpha= 0.3) +
  labs(y = NULL) +
  bayesplot::theme_default() +
  theme(plot.margin = unit(c(5, 20, 5, 0), "pt")) -> p1

bayesplot::mcmc_trace(posterior, facet_args = list(ncol = 3)) +
  labs(y = NULL) +
  bayesplot::theme_default() +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 8),
        plot.margin = unit(c(5, 20, 5, 0), "pt")) -> p2

print(plot_grid(p1, p2, ncol = 1, labels = c("A. ", "B. "),
          rel_heights = c(1, 1.3), align = "v",
          label_size = 10))

dev.off()

# Training predictions include the fitted participant intercept. Predictions for
# the independent validation cohorts use the fixed effects and residual variance.
fitted_vals <- posterior_predict(model)
pred_vals <- posterior_predict(model, newdata = data2, re_formula = NA)
data1$fitted_mean <- pmax(LLOQ, apply(fitted_vals, 2, median))
data1$fitted_lower <- pmax(LLOQ, apply(fitted_vals, 2, quantile, probs = 0.025))
data1$fitted_upper <- pmax(LLOQ, apply(fitted_vals, 2, quantile, probs = 0.975))
data2$Estimate <- pmax(LLOQ, apply(pred_vals, 2, median))
data2$lower <- pmax(LLOQ, apply(pred_vals, 2, quantile, probs = 0.025))
data2$upper <- pmax(LLOQ, apply(pred_vals, 2, quantile, probs = 0.975))
# Stack predictions in the same sample order as the two input datasets.
all_draws <- cbind(fitted_vals, pred_vals)
# Seroprevalence: count observed positives within each group.
observed_pos <- samples %>%
  group_by(source, grp) %>%
  summarise(n = n(), mean = mean(Nt.adj >= positive_cutoff), .groups = "drop") %>%
  mutate(margin = 1.96 * sqrt(mean * (1 - mean) / n),
         lower = pmax(0, mean - margin), upper = pmin(1, mean + margin),
         Ab = "Observed") %>%
  select(source, grp, Ab, mean, lower, upper)

# For each group, calculate the positive fraction separately in each draw.
predicted_pos <- distinct(samples, source, grp)
predicted_pos$mean <- NA_real_
predicted_pos$lower <- NA_real_
predicted_pos$upper <- NA_real_
for (i in seq_len(nrow(predicted_pos))) {
  in_group <- samples$grp == predicted_pos$grp[i] &
    samples$source == predicted_pos$source[i]
  fraction_positive <- rowMeans(all_draws[, in_group, drop = FALSE] >= positive_cutoff)
  predicted_pos$mean[i] <- mean(fraction_positive)
  predicted_pos$lower[i] <- quantile(fraction_positive, 0.025)
  predicted_pos$upper[i] <- quantile(fraction_positive, 0.975)
}
predicted_pos$Ab <- "Bayesian predicted"
pos <- bind_rows(predicted_pos, observed_pos)
rm(all_draws)

# The fitted curve summarises the expected titre, without residual variation.
new_data1 <- data.frame(pre_F_IgG = rep(seq(1.8, 6.6, 0.1), times = 4),
                              grp = rep(levels(data1$grp), each = 49),
                              kid = "1")
new_data1$age_effect <- factor(new_data1$grp, levels = levels(data1$age_effect))
pred_vals_1 <- fitted(model, newdata = new_data1, re_formula = NA)
colnames(pred_vals_1)[c(3, 4)] <- c("lower", "upper")
new_data1 <- cbind(new_data1, pred_vals_1)
new_data1$Estimate <- pmax(new_data1$Estimate, LLOQ)
new_data1$lower <- pmax(new_data1$lower, LLOQ)
new_data1$upper <- pmax(new_data1$upper, LLOQ)
new_data2 <- new_data1
new_data1$set <- "Training data"
new_data2$set <- "Validation data"
new_data <- rbind(new_data1, new_data2)
rm(pred_vals_1, pred_vals, fitted_vals, new_data1, new_data2)

# Performance by age group ----
data1$set <- "Training data"
data1$covered <- with(data1, Nt.adj >= fitted_lower & Nt.adj <= fitted_upper)

data1 %>%
  group_by(set, grp) %>%
  summarise(
    r = cor(fitted_mean, Nt.adj, method = "spearman"),
    p_value = if (n() >= 3 && is.finite(r)) cor.test(fitted_mean, Nt.adj, method = "spearman", exact = FALSE)$p.value else NA_real_,
    NRMSE = round(sqrt(mean((fitted_mean - Nt.adj)^2, na.rm = TRUE))/sd(Nt.adj), 2),
    r2_pred = NA,
    coverage = mean(covered, na.rm = TRUE),
    n = sum(complete.cases(fitted_mean, Nt.adj))) -> rho

rho <- rho %>%
  mutate(p_text = if_else(p_value < 0.001, "< 0.001", sprintf("== %.3f", p_value)),
         label1 = if_else(is.na(p_value), "'Spearman correlation undefined'",
                          sprintf("'Spearman'~italic(rho) == %.2f * ','~italic(P) %s", r, p_text)))
rho$label2 <- paste0("'NRMSE' == ", round(rho$NRMSE, 2))
rho$label3 <- sprintf("CP == %.2f * '%%'", 100 * rho$coverage)
rho$label4 <- rep("", nrow(rho))

data2$set <- "Validation data"
data2$covered <- with(data2, Nt.adj >= lower & Nt.adj <= upper)

data2 %>%
  group_by(set, grp) %>%
  summarise(
    r = cor(Estimate, Nt.adj, method = "spearman"),
    p_value = if (n() >= 3 && is.finite(r)) cor.test(Estimate, Nt.adj, method = "spearman", exact = FALSE)$p.value else NA_real_,
    NRMSE = round(sqrt(mean((Estimate - Nt.adj)^2, na.rm = TRUE))/sd(Nt.adj), 2),
    r2_pred = 1 - sum((Nt.adj - Estimate)^2) / sum((Nt.adj - mean(Nt.adj))^2),
    coverage = mean(covered, na.rm = TRUE),
    n = sum(complete.cases(Estimate, Nt.adj))) -> rho2

rho2 <- rho2 %>%
  mutate(p_text = if_else(p_value < 0.001, "< 0.001", sprintf("== %.3f", p_value)),
         label1 = if_else(is.na(p_value), "'Spearman correlation undefined'",
                          sprintf("'Spearman'~italic(rho) == %.2f * ','~italic(P) %s", r, p_text)))
rho2$label2 <- paste0("'NRMSE' == ", round(rho2$NRMSE, 2))
rho2$label3 <- sprintf("CP == %.2f * '%%'", 100 * rho2$coverage)
rho2$label4 <- sprintf("R[pred]^2 == %.2f * '%%'", 100 * rho2$r2_pred)
rho <- rbind(rho2, rho)
rho$facet <- paste(rho$set, rho$grp)

# A. Model fit  ----
data1 <- data1 %>% select(set, source, grp, pre_F_IgG, fitted_mean, Nt.adj)
data2 <- data2 %>% select(set, source, grp, pre_F_IgG, Estimate, Nt.adj)
data2 <- rename(data2, fitted_mean = Estimate)
data <- rbind(data1, data2)
data$source <- factor(data$source,c("MN", "CRS", "CH","CRS24_25"))

data$facet <- paste(data$set, data$grp)
new_data$facet <- paste(new_data$set, new_data$grp)

ggplot(data = data) +
  facet_wrap(~facet, ncol = 4, labeller =
               labeller(facet = c("Training data 1" = "0-<5y",
                                  "Training data 2" = "5-12y",
                                  "Training data 3" = "13-64y",
                                  "Training data 4" = "65+y",
                                  "Validation data 1" = "0-<5y",
                                  "Validation data 2" = "5-12y",
                                  "Validation data 3" = "13-64y",
                                  "Validation data 4" = "65+y"))) +
  geom_point(shape = 1, alpha = 0.8,
             aes(x = pre_F_IgG, y = Nt.adj, color = source)) +
  geom_ribbon(data = new_data, alpha = 0.3, fill = "grey",
              aes(x = pre_F_IgG, ymin = lower, ymax = upper)) +
  geom_line(data = new_data, color = "black",
            aes(x = pre_F_IgG, y = Estimate)) +
  scale_color_manual("Data sources",
                     breaks = c("MN", "CRS", "CH", "CRS24_25"),
                     labels = c("Mother-neonate cohort",
                                "Cross-sectional study (2021)",
                                "Pediatric cohort",
                                "Cross-sectional study (2024-2025)"),
                     values = c("#97c1e7", "#b8aeeb", "#f5bcbc", "#C9A05B")) +
  scale_x_continuous(name = "RSV pre-F IgG titers",
                     limits = c(1.5, 6.9),expand = c(0, 0),
                     breaks = c(2, 3, 4, 5, 6),
                     labels = c(expression(10^2), expression(10^3), expression(10^4),
                                expression(10^5), expression(10^6))) +
  scale_y_continuous(name = "RSV nAb titers",
                     limits = c(3, max(14, data$Nt.adj, data$fitted_mean) + 0.15),expand = c(0, 0),
                     breaks = seq(4, 12, 2),
                     labels = c(expression(2^4), expression(2^6), expression(2^8),
                                expression(2^10), expression(2^12))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 10, face = "bold"),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 9),
        legend.background = element_rect(fill = NA),
        legend.key.size = unit(15, "pt"),
        legend.position = "top",
        plot.margin = unit(c(10, 10, 10, 10), "pt")) ->  p

ragg::agg_tiff("Fig S4 Add model fitting.tiff", width = 10.5,
     height= 5,  units = "in", compression = "lzw", res = 600)
print(p)
dev.off()

# B. Age group ----
data$facet <- paste(data$set, data$grp)
ggplot(data = data) +
  facet_wrap(~facet, ncol = 4, labeller =
               labeller(facet = c("Training data 1" = "0-<5y",
                                  "Training data 2" = "5-12y",
                                  "Training data 3" = "13-64y",
                                  "Training data 4" = "65+y",
                                  "Validation data 1" = "0-<5y",
                                  "Validation data 2" = "5-12y",
                                  "Validation data 3" = "13-64y",
                                  "Validation data 4" = "65+y"))) +
  geom_point(shape = 1, alpha = 0.8,
             aes(x = fitted_mean, y = Nt.adj, color = source)) +
  geom_text(data = rho, hjust = 0,
            aes(x = 4.1, y =12.8, label = label1), size = 2.5, parse = T) +
  geom_text(data = rho, hjust = 0,
            aes(x = 4.1, y =11.65, label = label2), size = 2.5, parse = T) +

  geom_text(data = rho, hjust = 0,
            aes(x = 4.1, y =10.5, label = label3), size = 2.5, parse = T) +

  geom_text(data = rho, hjust = 0,
            aes(x = 4.1, y =9.35, label = label4), size = 2.5, parse = T) +
  geom_abline(slope = 1, linetype = "dashed", color = "grey") +
  scale_color_manual("Data sources",
                     breaks = c("MN", "CRS", "CH", "CRS24_25"),
                     labels = c("Mother-neonate cohort",
                                "Cross-sectional study (2021)",
                                "Pediatric cohort",
                                "Cross-sectional study (2024-2025)"),
                     values = c("#97c1e7", "#b8aeeb", "#f5bcbc", "#C9A05B")) +
  scale_x_continuous(name = "Bayesian predicted nAb titers",
                     limits = c(3, max(14, data$Nt.adj, data$fitted_mean) + 0.15),expand = c(0, 0),
                     breaks = seq(4, 12, 2),
                     labels = c(expression(2^4), expression(2^6), expression(2^8),
                                expression(2^10), expression(2^12))) +
  scale_y_continuous(name = "Observed nAb titers",
                     limits = c(3, max(14.1, data$Nt.adj, data$fitted_mean) + 0.15),expand = c(0, 0),
                     breaks = seq(4, 12, 2),
                     labels = c(expression(2^4), expression(2^6), expression(2^8),
                                expression(2^10), expression(2^12))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 10, face = "bold"),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 8),
        legend.background = element_rect(fill = NA),
        legend.position = "top",
        plot.margin = unit(c(10, 10, 10, 10), "pt")) ->  q

ragg::agg_tiff("Fig S5 Add model performance.tiff", width = 10.5,
     height= 5,  units = "in", compression = "lzw", res = 600)
print(q)
dev.off()

rm(rho, rho2, p, q, p1, p2, new_data, b_pars)

# Population-level GMT and seroprevalence ----
# Figures 4 and S6 use the same serum-level summaries in the four cohorts.
# Each column shows the distribution of titres above the seroprevalence panel.
cohorts <- c("MN", "CRS", "CH", "CRS24_25")
palettes <- list(c("#2171B5", "#9ECAE1"), c("#7d70d6", "#b8aeeb"),
                 c("#d77474", "#f5bcbc"), c("#D4AD42", "#E8CE82"))
samples <- bind_rows(
  transmute(data, source, grp, value = fitted_mean, Ab = "Bayesian predicted"),
  transmute(data, source, grp, value = Nt.adj, Ab = "Observed")
)
panels <- list()
for (i in seq_along(cohorts)) {
  cohort <- cohorts[i]
  d <- filter(samples, source == cohort)
  sero <- filter(pos, source == cohort)
  gmt <- summarise(group_by(d, grp, Ab), mean = mean(value), .groups = "drop")
  # A mean on the log2 scale is the log2 of the geometric mean titre.
  age_labels <- c("1" = "0-<5y", "2" = "5-12y", "3" = "13-64y", "4" = "65+y")
  if (cohort == "CH") age_labels[c("1", "3")] <- c("1-<5y", "13-19y")
  dodge <- position_dodge(width = 0.65)
  colours <- list(scale_fill_manual(NULL, values = palettes[[i]]),
                  scale_color_manual(NULL, values = palettes[[i]]))
  theme_panel <- theme_bw() + theme(panel.grid = element_blank())
  titre <- ggplot(d, aes(grp, value, fill = Ab, colour = Ab)) +
    geom_boxplot(width = .55, linewidth = .2, alpha = .4, outlier.alpha = .2,
                 position = dodge) +
    geom_point(data = gmt, aes(y = mean), position = dodge) +
    geom_text(data = gmt, aes(y = mean, label = round(mean, 2)),
              position = dodge, vjust = -0.7, size = 2.8, show.legend = FALSE) +
    colours + scale_x_discrete(NULL, labels = age_labels) +
    scale_y_continuous(if (i == 1) "RSV nAb titers" else NULL,
                       breaks = seq(4, 14, 2),
                       labels = scales::label_math(2^.x)) +
    coord_cartesian(ylim = c(3, 14.5)) + theme_panel +
    theme(legend.position = "top", axis.text.x = element_blank())
  prop <- ggplot(sero, aes(grp, mean, fill = Ab, colour = Ab, group = Ab)) +
    geom_col(position = dodge, width = .55, linewidth = .2, alpha = .45) +
    geom_errorbar(aes(ymin = lower, ymax = upper), position = dodge, width = 0) +
    geom_text(aes(y = upper + .045, label = round(mean * 100, 1)),
              position = dodge, colour = "black", size = 2.8) +
    colours + scale_x_discrete("Age groups", labels = age_labels) +
    scale_y_continuous(if (i == 1) "Seroprevalence (%)" else NULL,
                       breaks = seq(0, 1, .2), labels = seq(0, 100, 20)) +
    coord_cartesian(ylim = c(0, 1.15)) + theme_panel +
    theme(legend.position = "none")
  panels <- c(panels, list(titre, prop))
}
population_plot <- cowplot::plot_grid(plotlist = panels, nrow = 2, ncol = 4, byrow = FALSE,
                   rel_widths = c(3.2, 4, 3.2, 4), rel_heights = c(1.1, 1),
                   labels = paste0(LETTERS[c(1, 3, 5, 7, 2, 4, 6, 8)], "."),
                   label_size = 10)
ragg::agg_tiff("Fig S6 Pop_agreement_add.tiff", width = 18,
     height = 5,
     units = "in", compression = "lzw", res = 600)
print(population_plot)
dev.off()
