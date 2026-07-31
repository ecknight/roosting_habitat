# ---
# title: CONI roost habitat selection - prediction testing
# author: Elly Knight
# created: November 9, 2021
# updated: June 11, 2025
# ---

# Preamble - load packages
library(tidyverse) # data wrangling
library(brms) # bayesian modelling for dummies

#1. Get the betas & sample ----
betas <- read.csv("Results/betas.csv")

set.seed(1)
betas.overall <- betas |> 
  mutate(group = ifelse(season %in% c("Breed", "Winter"), "Stationary", "Migration"),
         group = factor(group, levels=c("Stationary", "Migration")),
         absvalue = abs(value))  |> 
  group_by(season, cov, scale) |> 
  sample_n(1000) |> 
  ungroup()

#2. P1 Niche-switching ----

lm.additive <- brm(value ~ season + cov + scale, data=betas.overall,
                   chains = 3, cores = 3, thin=20, control = list(adapt_delta = 0.9),
                   warmup = 1000, iter = 5000)

lm.interaction <- brm(value ~ season*cov + scale, data=betas.overall,
                   chains = 3, cores = 3, thin=20, control = list(adapt_delta = 0.9),
                   warmup = 1000, iter = 5000)

# Compare models
lm.additive <- add_criterion(lm.additive, "loo")
lm.interaction <- add_criterion(lm.interaction, "loo")

loo_compare(
  lm.interaction,
  lm.additive
)

#3. P2 Strength-switching ----

lm.strength <- brm(absvalue ~ group + scale + (1|cov), data=betas.overall,
                   chains = 3, cores = 3, thin=20, control = list(adapt_delta = 0.9),
                   warmup = 1000, iter = 5000)
lm.strength

#4. P2b Migration strength comparison ----

betas.mig <- dplyr::filter(betas.overall, group=="Migration")

lm.strength.mig <- brm(absvalue ~ season + scale + (1|cov), data=betas.mig,
                   chains = 3, cores = 3, thin=20, control = list(adapt_delta = 0.9),
                   warmup = 1000, iter = 5000)
lm.strength.mig


#5. P3 Scale-switching -----

lm.scale <- brm(absvalue ~ scale*group + (1|cov), data=betas.overall,
                           chains = 3, cores = 3, thin=20, control = list(adapt_delta = 0.9),
                           warmup = 1000, iter = 5000)
lm.scale

save(lm.additive, lm.interaction, lm.strength, lm.strength.mig, lm.scale, file=("Results/PredictionTests.RData"))

#6. P3 Correlation between scales ----

#6a. Get data ----
betas.ci <- read.csv("Results/beta_summary.csv")

#6b. Wrangle ----
betas.mn <- betas.ci |> 
  dplyr::select(scale, season, cov, mean) |> 
  unique() |> 
  pivot_wider(names_from=scale, values_from=mean)

#6c. Visualize ----
ggplot(betas.mn) +
  geom_abline(aes(intercept=0, slope=1), linetype="dashed") +
  geom_point(aes(x=pt, y=hr, colour=cov, pch=season), size=3)

#6d. Test ----
cor(betas.mn$pt, betas.mn$hr)
