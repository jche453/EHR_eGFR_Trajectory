# Author: Junyu Chen
# Adapted from: Samvida S. Venkatesh & George Nicholson
# Date: 05/02/25

library(argparse)
library(splines)
library(tidyverse)
library(RColorBrewer)
theme_set(theme_bw())

RANDOM_SEED <- 082094
set.seed(RANDOM_SEED)

SEX_STRATA <- "M"

# Specify directories
hidim_mods_path <- "/projects/sunlab/Students_Work/Junyu_work/Aim2/01-VACS/02-Nonlinear/hidim_mods_path" # REDACTED
plotdir <- paste0(hidim_mods_path, "/plots/")
resdir <- paste0(hidim_mods_path, "/results/")

raw_dat <- readRDS(paste0(hidim_mods_path, "/data/dat_to_model_standardised.rds"))$egfr$M
# Randomly select 15 individuals for plot
name_select = names(table(raw_dat$eid)[table(raw_dat$eid)>10])
plot_indivs <- sample(name_select, 15, replace = F) 

# ==========================================================================
# Plot fot AR1 RHO
# Load data ----
model_dat1 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.9_SD2.5_INTERCEPT100.rds"))
model_dat2 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.99_SD2.5_INTERCEPT100.rds"))
model_dat3 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.999_SD2.5_INTERCEPT100.rds"))

# Extract information from each model
B1 <- model_dat1$B
spline_posteriors1 <- model_dat1$spline_posteriors
model_resid_var1 <- model_dat1$resid_var

B2 <- model_dat2$B
spline_posteriors2 <- model_dat2$spline_posteriors
model_resid_var2 <- model_dat2$resid_var

B3 <- model_dat3$B
spline_posteriors3 <- model_dat3$spline_posteriors
model_resid_var3 <- model_dat3$resid_var

# Plot fitted values for sample data ----

pred_sample <- lapply(plot_indivs, function (id) {
  pred_value1 <- B1 %*% spline_posteriors1[[id]]$mu
  sd_pred1 <- sqrt(diag(B1 %*% spline_posteriors1[[id]]$Sig %*% t(B1)) * model_resid_var1)
  pred_value2 <- B2 %*% spline_posteriors2[[id]]$mu
  sd_pred2 <- sqrt(diag(B2 %*% spline_posteriors2[[id]]$Sig %*% t(B2)) * model_resid_var2)
  pred_value3 <- B3 %*% spline_posteriors3[[id]]$mu
  sd_pred3 <- sqrt(diag(B3 %*% spline_posteriors3[[id]]$Sig %*% t(B3)) * model_resid_var3)

  res <- data.frame(eid = id,
                    t_diff = c(1:length(pred_value1), 1:length(pred_value2), 1:length(pred_value3)),
                    fit_mean = c(pred_value1, pred_value2, pred_value3),
                    fit_sd = c(sd_pred1, sd_pred2, sd_pred3),
                    RHO = c(rep(0.9, length(pred_value1)), rep(0.99, length(pred_value2)), rep(0.999, length(pred_value3))))
  return (res)
})
pred_sample <- bind_rows(pred_sample)
pred_sample$RHO = factor(pred_sample$RHO, levels = c(0.9, 0.99, 0.999))

raw_sample <- raw_dat %>% filter(eid %in% plot_indivs)

colpal_use <- brewer.pal(n = 9, "Blues")[3, 6, 9]

fit_plot <- ggplot(pred_sample, aes(x = t_diff)) +
  facet_wrap(~eid, nrow = 3, ncol = 5, scales = "free_y") +
  geom_point(data = raw_sample,
             aes(x = t_diff, y = value_fulladj_norm)) +
  geom_line(aes(y = fit_mean, colour = RHO)) +
  scale_color_manual(values = colpal_use) + 
  scale_x_continuous(guide = guide_axis(check.overlap = TRUE),
                     breaks = scales::pretty_breaks(n = 3)) +
  scale_y_continuous(guide = guide_axis(check.overlap = TRUE),
                     breaks = scales::pretty_breaks(n = 3)) +
  theme(text = element_text(size = 15),
        strip.text.x = element_text(size = 0)) +
  labs(x = "", 
       y = "Confounder-adj eGFR")

pdf(paste0(plotdir, "sample_pred_AR1RHO.pdf"), onefile = T, height = 9, width = 15)
print(fit_plot)
dev.off()

# ==========================================================================
# Plot for AR1_NOISE_SD
# Load data ----
model_dat1 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.99_SD0.5_INTERCEPT100.rds"))
model_dat2 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.99_SD2.5_INTERCEPT100.rds"))
model_dat3 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.99_SD10_INTERCEPT100.rds"))

# Extract information from each model
B1 <- model_dat1$B
spline_posteriors1 <- model_dat1$spline_posteriors
model_resid_var1 <- model_dat1$resid_var

B2 <- model_dat2$B
spline_posteriors2 <- model_dat2$spline_posteriors
model_resid_var2 <- model_dat2$resid_var

B3 <- model_dat3$B
spline_posteriors3 <- model_dat3$spline_posteriors
model_resid_var3 <- model_dat3$resid_var

# Plot fitted values for sample data ----
pred_sample <- lapply(plot_indivs, function (id) {
  pred_value1 <- B1 %*% spline_posteriors1[[id]]$mu
  sd_pred1 <- sqrt(diag(B1 %*% spline_posteriors1[[id]]$Sig %*% t(B1)) * model_resid_var1)
  pred_value2 <- B2 %*% spline_posteriors2[[id]]$mu
  sd_pred2 <- sqrt(diag(B2 %*% spline_posteriors2[[id]]$Sig %*% t(B2)) * model_resid_var2)
  pred_value3 <- B3 %*% spline_posteriors3[[id]]$mu
  sd_pred3 <- sqrt(diag(B3 %*% spline_posteriors3[[id]]$Sig %*% t(B3)) * model_resid_var3)
  
  res <- data.frame(eid = id,
                    t_diff = c(1:length(pred_value1), 1:length(pred_value2), 1:length(pred_value3)),
                    fit_mean = c(pred_value1, pred_value2, pred_value3),
                    fit_sd = c(sd_pred1, sd_pred2, sd_pred3),
                    NOISE_SD = c(rep(0.5, length(pred_value1)), rep(2.5, length(pred_value2)), rep(10, length(pred_value3))))
  return (res)
})

pred_sample <- bind_rows(pred_sample)
pred_sample$NOISE_SD = factor(pred_sample$NOISE_SD, levels = c(0.5, 2.5, 10))

raw_sample <- raw_dat %>% filter(eid %in% plot_indivs)

colpal_use <- brewer.pal(n = 9, "Oranges")[c(2,4,7)] 

fit_plot <- ggplot(pred_sample, aes(x = t_diff)) +
  facet_wrap(~eid, nrow = 3, ncol = 5, scales = "free_y") +
  geom_point(data = raw_sample,
             aes(x = t_diff, y = value_fulladj_norm)) +
  geom_line(aes(y = fit_mean, colour = NOISE_SD)) +
  scale_color_manual(values = colpal_use) + 
  scale_x_continuous(guide = guide_axis(check.overlap = TRUE),
                     breaks = scales::pretty_breaks(n = 3)) +
  scale_y_continuous(guide = guide_axis(check.overlap = TRUE),
                     breaks = scales::pretty_breaks(n = 3)) +
  theme(text = element_text(size = 15),
        strip.text.x = element_text(size = 0)) +
  labs(x = "", 
       y = "Confounder-adj eGFR")

pdf(paste0(plotdir, "sample_pred_AR1_NOISE_SD.pdf"), onefile = T, height = 12, width = 15)
print(fit_plot)
dev.off()

# ==========================================================================
# Plot fot AR1_INTERCEPT_SD
# Load data ----
model_dat1 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.99_SD2.5_INTERCEPT10.rds"))
model_dat2 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.99_SD2.5_INTERCEPT100.rds"))
model_dat3 <- readRDS(paste0(hidim_mods_path, "/results/fit_objects_RHO_0.99_SD2.5_INTERCEPT500.rds"))

# Extract information from each model
B1 <- model_dat1$B
spline_posteriors1 <- model_dat1$spline_posteriors
model_resid_var1 <- model_dat1$resid_var

B2 <- model_dat2$B
spline_posteriors2 <- model_dat2$spline_posteriors
model_resid_var2 <- model_dat2$resid_var

B3 <- model_dat3$B
spline_posteriors3 <- model_dat3$spline_posteriors
model_resid_var3 <- model_dat3$resid_var

# Plot fitted values for sample data ----

pred_sample <- lapply(plot_indivs, function (id) {
  pred_value1 <- B1 %*% spline_posteriors1[[id]]$mu
  sd_pred1 <- sqrt(diag(B1 %*% spline_posteriors1[[id]]$Sig %*% t(B1)) * model_resid_var1)
  pred_value2 <- B2 %*% spline_posteriors2[[id]]$mu
  sd_pred2 <- sqrt(diag(B2 %*% spline_posteriors2[[id]]$Sig %*% t(B2)) * model_resid_var2)
  pred_value3 <- B3 %*% spline_posteriors3[[id]]$mu
  sd_pred3 <- sqrt(diag(B3 %*% spline_posteriors3[[id]]$Sig %*% t(B3)) * model_resid_var3)
  
  res <- data.frame(eid = id,
                    t_diff = c(1:length(pred_value1), 1:length(pred_value2), 1:length(pred_value3)),
                    fit_mean = c(pred_value1, pred_value2, pred_value3),
                    fit_sd = c(sd_pred1, sd_pred2, sd_pred3),
                    INTERCEPT_SD = c(rep(10, length(pred_value1)), 
                                     rep(100, length(pred_value2)), 
                                     rep(500, length(pred_value3))))
  return (res)
})
pred_sample <- bind_rows(pred_sample)
pred_sample$INTERCEPT_SD = factor(pred_sample$INTERCEPT_SD, levels = c(10, 100, 500))

raw_sample <- raw_dat %>% filter(eid %in% plot_indivs)

colpal_use <- brewer.pal(n = 9, "Greens")[c(2,4,7)]

fit_plot <- ggplot(pred_sample, aes(x = t_diff)) +
  facet_wrap(~eid, nrow = 3, ncol = 5, scales = "free_y") +
  geom_point(data = raw_sample,
             aes(x = t_diff, y = value_fulladj_norm)) +
  geom_line(aes(y = fit_mean, colour = INTERCEPT_SD)) +
  scale_color_manual(values = colpal_use) + 
  scale_x_continuous(guide = guide_axis(check.overlap = TRUE),
                     breaks = scales::pretty_breaks(n = 3)) +
  scale_y_continuous(guide = guide_axis(check.overlap = TRUE),
                     breaks = scales::pretty_breaks(n = 3)) +
  theme(text = element_text(size = 15),
        strip.text.x = element_text(size = 0)) +
  labs(x = "Days from first measurement", 
       y = "Confounder-adj eGFR")

pdf(paste0(plotdir, "sample_pred_AR1_INTERCEPT_SD.pdf"), onefile = T, height = 12, width = 15)
print(fit_plot)
dev.off()