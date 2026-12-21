# ---
# title: CONI roost habitat selection - prediction testing
# author: Elly Knight
# ---

library(tidyverse)
source("R/selection.R")

analysis <- readRDS("Results/Models/SelectionAnalysis.rds")
betas <- analysis$betas
# All effects use a 0.1 increase on the model's 0-1 covariate scale.
increment <- 0.1

# P1: Compare each covariate's seasonal change with the mean change across covariates.
season.pairs <- combn(selection.seasons, 2, simplify = FALSE)
season.draws <- betas |>
  select(scale, draw, cov, season, value) |>
  pivot_wider(names_from = season, values_from = value)
niche.draws <- bind_rows(lapply(season.pairs, function(pair) {
  season.draws |>
    transmute(scale, draw, cov, contrast = paste(pair[2], "-", pair[1]),
              change = increment * (.data[[pair[2]]] - .data[[pair[1]]])) |>
    group_by(scale, draw) |>
    mutate(effect = change - mean(change)) |>
    ungroup() |>
    pivot_longer(c(change, effect), names_to = "metric", values_to = "value") |>
    mutate(prediction = "P1")
}))

# P2: Give each covariate and each season within a group equal weight.
strength.draws <- betas |>
  group_by(scale, draw, season) |>
  summarise(strength = mean(abs(increment * value)), .groups = "drop") |>
  pivot_wider(names_from = season, values_from = strength) |>
  transmute(scale, draw,
            `Migration - Stationary` = (FallMig + SpringMig - Breed - Winter) / 2,
            `SpringMig - FallMig` = SpringMig - FallMig) |>
  pivot_longer(-c(scale, draw), names_to = "contrast", values_to = "value") |>
  mutate(prediction = if_else(contrast == "Migration - Stationary", "P2", "P2b"),
         metric = "mean absolute effect", cov = NA_character_)

posterior.summary <- bind_rows(niche.draws, strength.draws) |>
  group_by(prediction, scale, contrast, cov, metric) |>
  summarise(estimate = mean(value), lower = quantile(value, 0.025),
            upper = quantile(value, 0.975), probability_positive = mean(value > 0),
            probability_negative = mean(value < 0), .groups = "drop")
write.csv(posterior.summary, "Results/PredictionContrasts.csv", row.names = FALSE)

# P3: Contrast local and landscape strength at each annual-cycle stage.
# Use paired bird bootstrap refits for cross-scale uncertainty.
scale_comparison <- function(draws) {
  strengths <- draws |>
    mutate(group = if_else(season %in% c("Breed", "Winter"), "Stationary", "Migration")) |>
    group_by(scale, season, group, cov) |>
    summarise(strength = mean(abs(increment * value)), .groups = "drop") |>
    group_by(scale, group) |>
    summarise(strength = mean(strength), .groups = "drop") |>
    pivot_wider(names_from = scale, values_from = strength) |>
    mutate(difference = pt - hr)
  stationary <- strengths$difference[strengths$group == "Stationary"]
  migration <- strengths$difference[strengths$group == "Migration"]
  signed <- draws |>
    group_by(scale, season, cov) |>
    summarise(effect = mean(increment * value), .groups = "drop") |>
    pivot_wider(names_from = scale, values_from = effect)
  tibble(contrast = c("Local - Landscape, Stationary", "Local - Landscape, Migration",
                      "Stationary difference - Migration difference",
                      "Local stronger in Stationary and Landscape stronger in Migration",
                      "Correlation of signed selection effects across scales"),
         value = c(stationary, migration, stationary - migration,
                   as.numeric(stationary > 0 && migration < 0), cor(signed$pt, signed$hr)))
}

# Sample each bird once per bootstrap slot, preserving all its seasons and both scales.
birds <- split(analysis$data, analysis$data$PinpointID)
set.seed(2)
replicates <- suppressWarnings(as.integer(Sys.getenv("CONI_BOOTSTRAP_REPS", "400")))
if (is.na(replicates) || replicates < 2L) stop("CONI_BOOTSTRAP_REPS must be at least two.")
scale.estimate <- scale_comparison(betas)
bootstrap.draws <- bind_rows(lapply(seq_len(replicates), function(i) {
  sample.ids <- sample.int(length(birds), length(birds), replace = TRUE)
  resampled <- bind_rows(lapply(seq_along(sample.ids), function(slot) {
    bird <- birds[[sample.ids[slot]]]
    mutate(bird, PinpointID = slot, ptID = paste0(slot, ":", ptID))
  }))
  fits <- setNames(lapply(selection.scales, function(scale) {
    fit <- fit_selection(selection_input(resampled, scale), burnin = 2000L,
                         samples = 4000L, thin = 4L, diagnostics = FALSE)
    list(draws = selection_draws(fit, scale), max_rhat = max(selection_rhat(fit)))
  }), selection.scales)
  draws <- bind_rows(lapply(fits, "[[", "draws"))
  message("Finished paired bird bootstrap replicate ", i, " of ", replicates)
  mutate(scale_comparison(draws), replicate = i,
         max_rhat_local = fits$pt$max_rhat, max_rhat_landscape = fits$hr$max_rhat)
}))
unstable <- bootstrap.draws |>
  filter(!is.finite(max_rhat_local) | !is.finite(max_rhat_landscape) |
           max_rhat_local > 1.1 | max_rhat_landscape > 1.1) |>
  distinct(replicate)
if (nrow(unstable) > 0) {
  warning(nrow(unstable), " bootstrap replicates had non-finite or >1.1 R-hat. ",
          "Check bootstrap.draws before interpreting the intervals.")
}

scale.summary <- bootstrap.draws |>
  group_by(contrast) |>
  summarise(lower = quantile(value, 0.025), upper = quantile(value, 0.975),
            bootstrap_fraction_positive = mean(value > 0), .groups = "drop") |>
  right_join(rename(scale.estimate, estimate = value), by = "contrast") |>
  # The crossover is an event. Its bootstrap frequency is the relevant summary.
  mutate(across(c(lower, upper), ~ if_else(grepl("^Local stronger", contrast), NA_real_, .x)))
write.csv(scale.summary, "Results/PredictionScaleBootstrap.csv", row.names = FALSE)

save(posterior.summary, scale.summary, niche.draws, strength.draws, bootstrap.draws,
     file = "Results/PredictionTests.RData")
