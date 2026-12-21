# ---
# title: CONI roost habitat selection - seasonal discrete choice models
# author: Elly Knight
# ---

library(tidyverse)
source("R/selection.R")

# Keep a single covariate scale across seasons, spatial scales, and refits.
dat <- read_selection_data()
inputs <- setNames(lapply(selection.scales, function(scale) selection_input(dat, scale)),
                   selection.scales)

#3. Visualize covs----

#3a. EVI----
ggplot(dat, aes(x=evi, fill=scale)) +
  geom_histogram() + 
  facet_wrap(~Season, scales="free")

ggplot(dat, aes(x=evi, y=used, colour=scale)) + 
  geom_jitter(size=0.5) +
  geom_smooth() +
  facet_wrap(~Season, scales="free")
#Use - consider polynomial

#3b. Probability treed----
ggplot(dat, aes(x=tree, fill=scale)) +
  geom_histogram() + 
  facet_wrap(~Season, scales="free")

ggplot(dat, aes(x=tree, y=used, colour=scale)) + 
  geom_jitter(size=0.5) +
  geom_smooth() +
  facet_wrap(~Season, scales="free")
#use - no polynomial

#3c. ALAN -----
ggplot(dat, aes(x=alan, fill=scale)) +
  geom_histogram() + 
  facet_wrap(~Season, scales="free")

ggplot(dat, aes(x=alan, y=used, colour=scale)) + 
  geom_jitter(size=0.5) +
  geom_smooth(method="lm") +
  facet_wrap(~Season, scales="free")
#use - consider polynomial

#3d. Human modification ----
ggplot(dat, aes(x=hmi, fill=scale)) +
  geom_histogram() + 
  facet_wrap(~Season, scales="free")

ggplot(dat, aes(x=hmi, y=used, colour=scale)) + 
  geom_jitter(size=0.5) +
  geom_smooth(method="lm") +
  facet_wrap(~Season, scales="free")
#use - no polynomial

#3e. Crop probability ----
ggplot(dat, aes(x=crop, fill=scale)) +
  geom_histogram() + 
  facet_wrap(~Season, scales="free")

ggplot(dat, aes(x=crop, y=used, colour=scale)) + 
  geom_jitter(size=0.5) +
  geom_smooth() +
  facet_wrap(~Season, scales="free")
#use - no polynomial

#3f. Water probability -----
ggplot(dat, aes(x=log(water), fill=scale)) +
  geom_histogram() + 
  facet_wrap(~Season, scales="free")

ggplot(dat, aes(x=log(water), y=used, colour=scale)) + 
  geom_jitter(size=0.5) +
  geom_smooth() +
  facet_wrap(~Season, scales="free")

# Test for covariance within each season and spatial scale.
vif.out <- list()
corr.out <- list()
for (scale in selection.scales) {
  for (season in selection.seasons) {
    covs <- dat |> filter(.data$scale == .env$scale, Season == season) |>
      select(all_of(selection.covs), hmi)
    group <- paste(scale, season)
    vif.out[[group]] <- data.frame(usdm::vif(covs), scale = scale, Season = season)
    corr.out[[group]] <- data.frame(cor(covs), scale = scale, Season = season)
  }
}
vif.out <- bind_rows(vif.out)
corr.out <- bind_rows(corr.out)

# Fit the four seasons jointly within each scale.
dir.create("Results/Models", recursive = TRUE, showWarnings = FALSE)
dir.create("Figures/Traceplots", recursive = TRUE, showWarnings = FALSE)
set.seed(1)
fits <- lapply(inputs, fit_selection)

betas <- bind_rows(lapply(selection.scales, function(scale) selection_draws(fits[[scale]], scale)))
beta.summary <- betas |>
  group_by(scale, season, cov) |>
  summarise(mean = mean(value), sd = sd(value),
            lower = quantile(value, 0.025), upper = quantile(value, 0.975),
            overlap0 = as.integer(lower <= 0 & upper >= 0), .groups = "drop")
write.csv(betas, "Results/betas.csv", row.names = FALSE)
write.csv(left_join(betas, beta.summary, by = c("scale", "season", "cov")),
          "Results/beta_summary.csv", row.names = FALSE)

for (scale in selection.scales) {
  fit <- fits[[scale]]
  saveRDS(fit, paste0("Results/Models/DiscreteChoice_", scale, ".rds"))
  jpeg(paste0("Figures/Traceplots/Traceplot_beta_", scale, "_", "%02d.jpeg"))
  coda::traceplot(fit[, grep("^mu", colnames(as.matrix(fit))), drop = FALSE])
  dev.off()
}

fit.checks <- bind_rows(lapply(selection.scales, function(scale) {
  fit <- fits[[scale]]
  draws <- as.matrix(fit)
  rhat <- selection_rhat(fit)
  tibble(scale = scale, parameter = names(rhat), rhat = unname(rhat),
         predictive_p = mean(draws[, "bpv"] >= 0))
}))
write.csv(fit.checks, "Results/SelectionDiagnostics.csv", row.names = FALSE)
# Save the inputs with the draws so bootstrap refits use exactly the same data and scaling.
saveRDS(list(data = dat, betas = betas), "Results/Models/SelectionAnalysis.rds")
