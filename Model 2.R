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

# Maternal delivery and infant follow-up records from the same cohort.
MN_data <- readxl::read_excel("mother-neonate_data.xlsx")
# Data preprocessing ----

# Convert age from years to days
MN_data$age <- MN_data$age * 365

# Restrict the analysis to infants younger than 180 days
data <- MN_data %>%
  filter(!Visit %in% c("M1", "M2"), age >= 0, age < 180) %>%
  # The earliest post-birth sample in this cohort was collected after one month.
  mutate(grp = factor(case_when(age == 0 ~ "At birth", age < 90 ~ "1-<3m",
                                TRUE ~ "3-<6m"),
                      levels = c("At birth", "1-<3m", "3-<6m")))

# Exclude observations potentially affected by RSV infection ----

# Exclude observations from the first increase in either pre-F IgG
# or neutralising antibody levels onwards to minimise the potential
# influence of RSV infection on maternal antibody decay.
data <- data %>%
  group_by(kid, mid) %>%
  arrange(age, .by_group = TRUE) %>%
  mutate(
    igg_increase = pre_F_IgG > lag(pre_F_IgG, default = first(pre_F_IgG)),
    nt_increase = Nt.adj > lag(Nt.adj, default = first(Nt.adj)),
    drop_flag = cumany(igg_increase | nt_increase)
  ) %>%
  filter(!drop_flag) %>%
  ungroup() %>%
  select(-igg_increase, -nt_increase, -drop_flag)

# Maternal antibody levels ----
# Extract maternal pre-F IgG levels measured at delivery
mat_data <- MN_data %>%
  filter(Visit == "M1") %>%
  select(mid, Maternal_pre_F_IgG = pre_F_IgG)
# Link maternal antibody levels to infant records
mat_data <- distinct(mat_data)
data <- left_join(data, mat_data, by = "mid")
rm(mat_data, MN_data)

# Prepare data for model development ----
# Define censoring status of neutralising antibody titres
data$Nt_C_cens <- ifelse(abs(data$Nt.adj - LLOQ) < 1e-8, "left", "none")
data$Nt.adj[data$Nt_C_cens == "left"] <- LLOQ

# Define infant age in days
data$Neonatal_age <- data$age

# Retain variables required for model fitting and evaluation
data <- data %>%
  select(
    kid, Visit,
    Nt.adj,
    Nt_C_cens,
    Maternal_pre_F_IgG,
    Neonatal_age,
    grp
  )

# Set seed ----
set.seed(20250919)

# Model fitting ----
model <- brm(
  bf(Nt.adj | cens(Nt_C_cens) ~
       Maternal_pre_F_IgG + Neonatal_age + (1 | kid)),
  data = data,
  family = gaussian(),
  seed = 20250919, chains = 4, cores = 4, warmup = 2500,
  iter = 5000
)

summary(model)
fitted_vals <- posterior_predict(model)
data$fitted_mean <- pmax(LLOQ, apply(fitted_vals, 2, median))
data$fitted_lower <- pmax(LLOQ, apply(fitted_vals, 2, quantile, probs = 0.025))
data$fitted_upper <- pmax(LLOQ, apply(fitted_vals, 2, quantile, probs = 0.975))
# Seroprevalence: count observed positives within each group.
observed_pos <- data %>%
  group_by(grp) %>%
  summarise(n = n(), mean = mean(Nt.adj >= positive_cutoff), .groups = "drop") %>%
  mutate(margin = 1.96 * sqrt(mean * (1 - mean) / n),
         lower = pmax(0, mean - margin), upper = pmin(1, mean + margin),
         Ab = "Observed") %>%
  select(grp, Ab, mean, lower, upper)

# For each group, calculate the positive fraction separately in each draw.
predicted_pos <- distinct(data, grp)
predicted_pos$mean <- NA_real_
predicted_pos$lower <- NA_real_
predicted_pos$upper <- NA_real_
for (i in seq_len(nrow(predicted_pos))) {
  in_group <- data$grp == predicted_pos$grp[i]
  fraction_positive <- rowMeans(fitted_vals[, in_group, drop = FALSE] >= positive_cutoff)
  predicted_pos$mean[i] <- mean(fraction_positive)
  predicted_pos$lower[i] <- quantile(fraction_positive, 0.025)
  predicted_pos$upper[i] <- quantile(fraction_positive, 0.975)
}
predicted_pos$Ab <- "Bayesian predicted"
pos <- bind_rows(predicted_pos, observed_pos)
data$covered <- with(data, Nt.adj >= fitted_lower & Nt.adj <= fitted_upper)

data %>%

  summarise(
    r = cor(fitted_mean, Nt.adj, method = "spearman"),
    p_value = if (n() >= 3 && is.finite(r)) cor.test(fitted_mean, Nt.adj, method = "spearman", exact = FALSE)$p.value else NA_real_,
    NRMSE = round(sqrt(mean((fitted_mean - Nt.adj)^2, na.rm = TRUE))/sd(Nt.adj), 2),
    coverage = mean(covered, na.rm = TRUE),
    n = sum(complete.cases(fitted_mean, Nt.adj))) -> rho

rho <- rho %>%
  mutate(p_text = if_else(p_value < 0.001, "< 0.001", sprintf("== %.3f", p_value)),
         label1 = if_else(is.na(p_value), "'Spearman correlation undefined'",
                          sprintf("'Spearman'~italic(rho) == %.2f * ','~italic(P) %s", r, p_text)))
rho$label2 <- paste0("'NRMSE' == ", round(rho$NRMSE, 2))
rho$label3 <- sprintf("CP == %.2f * '%%'", 100 * rho$coverage)

new_data1 <- data.frame(
  Maternal_pre_F_IgG = seq(3.8, 5.7, 0.1),
  Neonatal_age = 0, kid = 111)
fitted_vals <- fitted(model, newdata = new_data1, re_formula = NA)
new_data1$fitted_mean <- fitted_vals[, "Estimate"]
new_data1$fitted_lower <- fitted_vals[, "Q2.5"]
new_data1$fitted_upper <- fitted_vals[, "Q97.5"]

new_data2 <- data.frame(
  Maternal_pre_F_IgG = rep(c(4.2, 4.8, 5.4), each = 183),
  Neonatal_age = rep(seq(0, 365/2, 1), times = 3),
  kid = 111)
fitted_vals <- fitted(model, newdata = new_data2, re_formula = NA)
new_data2$fitted_mean <- fitted_vals[, "Estimate"]
new_data2$fitted_lower <- fitted_vals[, "Q2.5"]
new_data2$fitted_upper <- fitted_vals[, "Q97.5"]
new_data2$fitted_mean <- pmax(new_data2$fitted_mean, LLOQ)
new_data2$fitted_lower <- pmax(new_data2$fitted_lower, LLOQ)
new_data2$fitted_upper <- pmax(new_data2$fitted_upper, LLOQ)
rm(fitted_vals)

draws <- as_draws_df(model)
draws <- subset_draws(draws,
                      variable = c("b_Intercept",
                                   "b_Maternal_pre_F_IgG",
                                   "b_Neonatal_age"))
draws <- data.frame(draws)
# A one-unit decline on the log2 scale corresponds to a halving of titre.
half_life <- 1/-draws$b_Neonatal_age
median_half_life <- median(half_life)
lower_half_life <- quantile(half_life, 0.025)
upper_half_life <- quantile(half_life, 0.975)
half_life_label <- paste("Half-life: ", round(median_half_life, 2), " days\n95%CrI: ",
                         round(lower_half_life, 2), "-", round(upper_half_life, 2), sep = "")

maternal_seq <- seq(4.0, 5.5, by = 0.05)
draws_expanded <- draws[rep(1:nrow(draws), each = length(maternal_seq)), ]
draws_expanded$Maternal_pre_F_IgG <- rep(maternal_seq, times = nrow(draws))

draws_expanded <- draws_expanded %>%
  mutate(detectable_nAb_loss_age =
           (LLOQ - b_Intercept -
              b_Maternal_pre_F_IgG * Maternal_pre_F_IgG)/
           (b_Neonatal_age)) %>%
  group_by(Maternal_pre_F_IgG) %>%
  summarise(median = median(detectable_nAb_loss_age),
            lower = quantile(detectable_nAb_loss_age, 0.025),
            upper = quantile(detectable_nAb_loss_age, 0.975))

# A. Mothers at deliver and neonates at birth ----
data_trans <- data %>% filter(Visit == "C1")
birth_label <- "'Spearman correlation undefined'"
if (nrow(data_trans) >= 3 && n_distinct(data_trans$Maternal_pre_F_IgG) > 1 &&
    n_distinct(data_trans$Nt.adj) > 1) {
  birth_cor <- cor.test(data_trans$Maternal_pre_F_IgG, data_trans$Nt.adj,
                        method = "spearman", exact = FALSE)
  birth_p <- if (birth_cor$p.value < 0.001) "< 0.001" else sprintf("== %.3f", birth_cor$p.value)
  birth_label <- sprintf("'Spearman'~italic(rho) == %.2f * ','~italic(P) %s", birth_cor$estimate, birth_p)
}

ggplot() +
  geom_ribbon(data = new_data1, fill = "#9ECAE1" , alpha = 0.3,
              aes(x = Maternal_pre_F_IgG, ymin = fitted_lower,
                  ymax = fitted_upper)) +
  geom_point(data = data %>% filter(Visit == "C1"),
             aes(x = Maternal_pre_F_IgG, y = Nt.adj), color = "#9ECAE1", alpha = 0.5) +
  geom_line(data = new_data1, aes(x = Maternal_pre_F_IgG, y = fitted_mean),
            color = "#08519C") +
  scale_x_continuous(name = "Maternal pre-F IgG at delivery",
                     limits = c(3.75, 5.75), expand = c(0, 0),
                     breaks = seq(3.5, 5.5, 0.5),
                     labels = c(expression(10^3.5), expression(10^4),
                                expression(10^4.5), expression(10^5),
                                expression(10^5.5))) +
  scale_y_continuous(name = "Neonatal nAb at birth",
                     limits = c(3.9, 12.1),expand = c(0, 0),
                     breaks = seq(4, 12, 2),
                     labels = c(expression(2^4), expression(2^6), expression(2^8),
                                expression(2^10), expression(2^12))) +
  annotate("text", x = 3.9, y =11.2, label = birth_label, parse = TRUE,
           size = 3, vjust = 0, hjust = 0) +
  theme_bw() +
  theme(plot.background = element_blank(),

        panel.background = element_blank(),
        plot.margin = margin(l = 10, t = 15, b = 10, unit = "pt"),
        panel.grid = element_blank(),
        panel.border = element_rect(fill = "transparent"))  -> p1
rm(new_data1, data_trans)

# B. Individual plot ----
ggplot() +
  geom_line(data = data, aes(x = Neonatal_age, y = Nt.adj, group = kid),
            linewidth = 0.2, alpha = 0.4, color = "#9ECAE1") +
  geom_point(data = data, aes(x = Neonatal_age, y = Nt.adj, group = kid, color = grp),
             alpha = 0.6) +
  geom_line(data = new_data2 %>% filter(fitted_mean > LLOQ),
            color = "#CB181D",
            aes(x = Neonatal_age, y = fitted_mean,
                group = factor(Maternal_pre_F_IgG),
                linetype = factor(Maternal_pre_F_IgG))) +
  annotate("segment", x = median_half_life, xend = median_half_life, y = 4.8, yend = 10.8,
           linetype = 1, color = "grey") +
  annotate("text", x = median_half_life, y = 4, size = 3,
           label = half_life_label, hjust = 0.5, vjust = 0.5) +
  scale_color_manual("Age groups",
                     breaks = c("At birth", "1-<3m", "3-<6m"),
                     labels = c("At birth", "1-<3m", "3-<6m"),
                     values = c("#97c1e7", "#b8aeeb", "#f5bcbc")) +
  scale_linetype_manual("Maternal pre-F IgG antibody levels",
                        breaks = c(4.2, 4.8, 5.4),
                        labels = c("Low", "Middle", "High"),
                        values = c(2, 4, 1),
                        guide = guide_legend(nrow = 1, byrow = TRUE )) +
  scale_x_continuous(name = "Age, days",
                     limits = c(-22, 195), expand = c(0, 0),
                     breaks = c(0, 60, 120, 180)) +
  scale_y_continuous(name = "RSV nAb titers",
                     limits = c(3, 12.1),expand = c(0, 0),
                     breaks = seq(4, 12, 2),
                     labels = c(expression(2^4),
                                expression(2^6), expression(2^8),
                                expression(2^10), expression(2^12))) +
  theme_bw() +
  theme(panel.background = element_blank(),

        legend.position = "top",
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 9),
        legend.background = element_blank(),
        legend.direction = "horizontal",

        plot.margin = margin(l = 10, t = 15, b = 10,  unit = "pt"),
        panel.grid = element_blank()) -> p2

rm(new_data2, half_life, half_life_label)

# C. Age at loss of detectable nAbs ----
tmp <- draws_expanded %>%
  filter(round(Maternal_pre_F_IgG, 2) %in% c(4.2, 4.8, 5.4)) %>%
  transmute(x = Maternal_pre_F_IgG, y = median)

ggplot(data = draws_expanded) +
  geom_line(aes(x = Maternal_pre_F_IgG, y = median), color = "#CB181D") +
  geom_ribbon(aes(x = Maternal_pre_F_IgG, ymin = lower, ymax = upper),
              alpha = 0.3, fill = "grey") +
  geom_point(data = tmp, aes(x = x, y = y), color = "#CB181D") +
  geom_segment(data = tmp, aes(x = x, xend = x, y = 60, yend = y,
                               linetype = factor(x)), color = "#CB181D") +
  scale_linetype_manual("Maternal pre-F IgG antibody levels",
                        breaks = c(4.2, 4.8, 5.4),
                        labels = c("Low", "Middle", "High"),
                        values = c(2, 4, 1),
                        guide = guide_legend(nrow = 1, byrow = TRUE )) +

  scale_x_continuous(name = "Maternal pre-F IgG at delivery",
                     limits = c(3.9, 5.6), expand = c(0, 0),
                     breaks = seq(4.2, 5.4, 0.3),
                     labels = c(expression(10^4.2), expression(10^4.5), expression(10^4.8),
                                expression(10^5.1), expression(10^5.4))) +
  scale_y_continuous("Age at loss of detectable nAbs, days",
                     breaks = seq(60, 210, 20)) +
  coord_cartesian(ylim = c(60, 210)) +
  theme_bw() +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        legend.background = element_blank(),
        legend.title = element_text(size = 9),
        plot.margin = margin(l = 25, t = 15, b = 10, r = 10, unit = "pt"),
        legend.position = "top") -> p2.1

rm(draws, draws_expanded, tmp, maternal_seq,
   lower_half_life, upper_half_life, median_half_life)

# D. Agreement ----
data$grp <- factor(data$grp, c("At birth", "1-<3m", "3-<6m"))
data %>% ggplot() +
  geom_abline(slope = 1, linetype = "dashed") +
  geom_point(aes(x = fitted_mean, y = Nt.adj, color = grp),
             alpha = 0.8) +
  scale_color_manual("Age groups",
                     breaks = c("At birth", "1-<3m", "3-<6m"),
                     labels = c("At birth", "1-<3m", "3-<6m"),
                     values = c("#97c1e7", "#b8aeeb", "#f5bcbc")) +
  scale_x_continuous("Bayesian predicted nAb titers",
                     limits = c(3.5, 11.5),expand = c(0, 0),
                     breaks = seq(4, 11, 1),
                     labels = c(expression(2^4), expression(2^5), expression(2^6),
                                expression(2^7), expression(2^8), expression(2^9),
                                expression(2^10), expression(2^11))) +
  scale_y_continuous("Observed nAb titers",
                     limits = c(3.5, 11.5),expand = c(0, 0),
                     breaks = seq(4, 11, 1),
                     labels = c(expression(2^4), expression(2^5), expression(2^6),
                                expression(2^7), expression(2^8), expression(2^9),
                                expression(2^10), expression(2^11))) +
  annotate("text", x = 4, y =10.9, label = rho$label1,
           size = 3, vjust = 0, hjust = 0, parse = T) +
  annotate("text", x = 4, y =10.5, label = rho$label2,
           size = 3, vjust = 0, hjust = 0, parse = T) +
  annotate("text", x = 4, y =10.1, label = rho$label3,
           size = 3, vjust = 0, hjust = 0, parse = T) +
  theme_bw() +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(l = 5, t = 20, b = 10, unit = "pt"),
        legend.background = element_blank(),
        legend.text = element_text(size = 10),
        legend.position = "none") -> p3

ggplot() +
  geom_density(data = data, aes(x = Nt.adj - fitted_mean),
               linewidth = 0.2, color = "black",
               fill = "#EF3B2C", alpha = 0.1) +

  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  scale_x_continuous("Residuals", limits = c(-2.5, 2.5)) +
  scale_y_continuous("Density") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "transparent",
                                        color = "transparent"),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 8),
        plot.background = element_rect(fill = "transparent",
                                       color = "transparent")) -> p3.1

# E. GMTs ----
tmp1 <- data[, c("grp", "fitted_mean")]
tmp2 <- data[, c("grp", 'Nt.adj')]
colnames(tmp1) <- c("grp", "value")
colnames(tmp2) <- c("grp", "value")
tmp1$Ab <- "Bayesian predicted"
tmp2$Ab <- "Observed"
tmp <- rbind(tmp1, tmp2)
GMT1 <- data %>% group_by(grp) %>% summarise(mean = mean(fitted_mean))
GMT2 <- data %>% group_by(grp) %>% summarise(mean = mean(Nt.adj))
GMT1$Ab <- "Bayesian predicted"
GMT2$Ab <- "Observed"
GMT <- rbind(GMT1, GMT2)

ggplot() +
  geom_boxplot(data = tmp, aes(x = grp, y = value, fill = Ab, color = Ab),
               position = position_dodge(0.4),
               linewidth = 0.2, alpha = 0.4, outlier.alpha = 0.2,  width =0.4) +
  geom_point(data = GMT, aes(x = grp, y = mean, color = Ab),
             position = position_dodge(0.4)) +
  geom_text(data = GMT, aes(x = grp, y = mean, group = Ab,
                            label = round(mean, 2)), vjust = -0.8,
            position = position_dodge(0.4), size = 2.8) +
  scale_fill_manual(name = "", values = c("#FCBBA1", "#9ECAE1")) +
  scale_color_manual(name = "", values = c("#FCBBA1", "#9ECAE1")) +
  scale_x_discrete(name = "Age groups",
                   breaks = c("At birth", "1-<3m", "3-<6m"),
                   labels = c("At birth", "1-<3m", "3-<6m"),
                   expand = c(0.05, 0.2)) +
  scale_y_continuous(name = "RSV nAb titers",
                     limits = c(3, 12),expand = c(0, 0),
                     breaks = seq(4, 10, 2),
                     labels = c(expression(2^4), expression(2^6), expression(2^8),
                                expression(2^10))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        legend.text = element_text(size = 10),
        plot.margin = margin(l = 25, t = 10, b = 10, r = 10, unit = "pt"),
        legend.position = "top") -> p4

rm(GMT, GMT1, GMT2, tmp, tmp1, tmp2)

# F. Seroprevalence ----

ggplot() +
  geom_bar(data = pos, aes(x = grp, y = mean, group = Ab,
                           color = Ab, fill = Ab),
           stat = "identity", position = position_dodge(0.4),
           width = 0.4, alpha = 0.5, linewidth = 0.2) +
  geom_errorbar(data = pos, aes(x = grp, ymin = lower, ymax = upper,
                                group = Ab, color = Ab),
                stat = "identity", position = position_dodge(0.4),
                width = 0) +
  geom_text(data = pos, aes(x = grp, y = mean + 0.09,
                            label = round(100 * mean, 1)),
            position = position_dodge2(width = 1),
            color = "black", size = 3) +
  scale_fill_manual(name = "", values = c("#FCBBA1", "#9ECAE1")) +
  scale_color_manual(name = "", values = c("#FCBBA1", "#9ECAE1")) +
  scale_x_discrete(name = "Age groups",
                   breaks = c("At birth", "1-<3m", "3-<6m"),
                   labels = c("At birth", "1-<3m", "3-<6m"),
                   expand = c(0.2, 0.2)) +
  scale_y_continuous(name = "Seroprevalence (%)",
                     limits = c(0, 1.25), expand = c(0, 0),
                     breaks = seq(0, 1, 0.2),
                     labels = seq(0, 100, 20)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        legend.text = element_text(size = 10),
        plot.margin = margin(l = 25, t = 10, b = 10, r = 10, unit = "pt"),
        legend.position = "top") +
  guides(colour = "none", fill = "none") -> p5

rm(pos)

# Fig. S8 ----
data %>%
  group_by(grp) %>%
  summarise(
    r = cor(fitted_mean, Nt.adj, method = "spearman"),
    p_value = if (n() >= 3 && is.finite(r)) cor.test(fitted_mean, Nt.adj, method = "spearman", exact = FALSE)$p.value else NA_real_,
    RMSE = round(sqrt(mean((fitted_mean - Nt.adj)^2, na.rm = TRUE)), 2),
    NRMSE = round(sqrt(mean((fitted_mean - Nt.adj)^2, na.rm = TRUE))/sd(Nt.adj), 2),
    coverage = mean(covered, na.rm = TRUE),
    n = sum(complete.cases(fitted_mean, Nt.adj))) -> rho_by_age

rho_by_age <- rho_by_age %>%
  mutate(p_text = if_else(p_value < 0.001, "< 0.001", sprintf("== %.3f", p_value)),
         label1 = if_else(is.na(p_value), "'Spearman correlation undefined'",
                          sprintf("'Spearman'~italic(rho) == %.2f * ','~italic(P) %s", r, p_text)))
rho_by_age$label2 <- paste0("'NRMSE' == ", round(rho_by_age$NRMSE, 2))
rho_by_age$label3 <- sprintf("CP == %.2f * '%%'", 100 * rho_by_age$coverage)

data %>% ggplot() +
  facet_wrap(~grp, nrow = 1) +
  geom_abline(slope = 1, linetype = "dashed") +
  geom_point(aes(x = fitted_mean, y = Nt.adj, color = grp),
             alpha = 0.5) +
  geom_text(data = rho_by_age, aes(x = 4, y = 11.6, label = label1),
            size = 2.25, parse = T, hjust = 0, vjust = 0) +
  geom_text(data = rho_by_age, aes(x = 4, y = 11, label = label2),
            size = 2.25, parse = T, hjust = 0, vjust = 0) +
  geom_text(data = rho_by_age, aes(x = 4, y = 10.3, label = label3),
            size = 2.25, parse = T, hjust = 0, vjust = 0) +
  scale_color_manual("",
                     labels = c("At birth", "1-<3m", "3-<6m"),
                     values = c("#97c1e7", "#b8aeeb", "#f5bcbc")) +
  scale_x_continuous("Bayesian predicted nAb titers",
                     limits = c(3.5, 12.5),expand = c(0, 0),
                     breaks = seq(4, 12, 1),
                     labels = c(expression(2^4), expression(2^5), expression(2^6),
                                expression(2^7), expression(2^8), expression(2^9),
                                expression(2^10), expression(2^11), expression(2^12))) +
  scale_y_continuous("Observed nAb titers",
                     limits = c(3.5, 12.5),expand = c(0, 0),
                     breaks = seq(4, 12, 1),
                     labels = c(expression(2^4), expression(2^5), expression(2^6),
                                expression(2^7), expression(2^8), expression(2^9),
                                expression(2^10), expression(2^11), expression(2^12))) +
  theme_bw() +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 6)) -> q1

# Output ----
ragg::agg_tiff("Fig 5 Neonatal_nAb_Pred.tiff", width = 11, height = 8,
     units = "in", compression = "lzw", res = 600)

top <- ggarrange(p1, p2, p2.1, ncol = 3, align = "h",
                 labels = c("A.", "B.", "C."), common.legend = T,
                 font.label = list(size = 14, face = "bold"),
                 label.x = 0, label.y = 1)
right <- ggarrange(p4, p5, common.legend = T, nrow = 2,
                   labels = c("E.", "F."))
p3 <- p3 +
  inset_element(p3.1, left = 0.5, bottom = 0.02, right = 0.975, top = 0.4)

bottom <- ggarrange(p3, right, ncol = 2, labels = c("D.", ""),
                    label.x = 0, label.y = 0.95)

print(top / bottom + plot_layout(heights = c(1, 1.25)))

dev.off()

ragg::agg_tiff("Fig S7 Neonatal_nAb_Pred_Trace_Plot.tiff", width = 8, height = 7 * 0.5,
     units = "in", compression = "lzw", res = 600)
posterior <- as_draws(model)
b_pars <- grep("^b_", variables(posterior), value = TRUE)
posterior <- as_draws_array(posterior::subset_draws(posterior, variable = b_pars))
dimnames(posterior)[[3]] <- c("Intercept", "Maternal pre-F IgG", "Neonatal age")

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
          rel_heights = c(1, 1.5), align = "v",
          label_size = 10))
dev.off()

ragg::agg_tiff("Fig S8 Neonatal_nAb_Pred_by_age.tiff",
     width = 7, height = 2.5,
     units = "in", compression = "lzw", res = 600)
print(q1)
dev.off()

rm(p1, p2, p2.1, p3, p3.1, p4, p5, q1, top, bottom, right)

# Five-fold Cross-validation ----
set.seed(1234)
id <- unique(data$kid)
folds <- loo::kfold_split_random(K = 5, N = length(id))
df <- data.frame(kid = id, fold = folds)
data <- left_join(data, df, by = "kid")
rm(id, folds, df)

# All visits from a held-out infant stay together. Reuse the compiled Stan
# program and refit the model on the training infants in each fold.
results <- vector("list", 5)
for (k in seq_len(5)) {
  train_data <- filter(data, fold != k)
  test_data <- filter(data, fold == k)
  fit_k <- update(model, newdata = train_data, seed = 1234 + k, recompile = FALSE)
  y_pred <- posterior_predict(fit_k, newdata = test_data, re_formula = NA)
  predicted_median <- pmax(LLOQ, apply(y_pred, 2, median))
  observed <- test_data$Nt.adj
  residuals <- observed - predicted_median
  correlation <- cor.test(predicted_median, observed, method = "spearman", exact = FALSE)

  # The manuscript evaluated coverage in held-out infants on the latent scale.
  # Also report coverage with limits floored as in the observed-scale figures.
  lower <- apply(y_pred, 2, quantile, probs = 0.025)
  upper <- apply(y_pred, 2, quantile, probs = 0.975)
  results[[k]] <- data.frame(
    fold = k,
    NRMSE = sqrt(mean(residuals^2)) / sd(observed),
    r2_pred = 1 - sum(residuals^2) / sum((observed - mean(observed))^2),
    coverage_95 = mean(observed >= lower & observed <= upper),
    rho = unname(correlation$estimate),
    p_value = correlation$p.value,
    coverage_95_reported_scale = mean(observed >= pmax(LLOQ, lower) & observed <= pmax(LLOQ, upper))
  )
}
write.csv(bind_rows(results), "cross-validation.csv", row.names = FALSE)
