# roosting_habitat
Common nighthawk roosting habitat selection across the annual cycle

After regenerating the local and landscape covariate CSVs, run
`06.DiscreteChoice.R` and then `07.TestPredictions.R` from the repository root.
The selection models use JAGS and the R packages `rjags` and `coda`.

`Results/PredictionContrasts.csv` reports posterior intervals for the seasonal
contrasts within each scale. `Results/PredictionScaleBootstrap.csv` reports
percentile intervals from paired bird resampling for the scale comparison.
`Results/PredictionTests.RData` also retains the bootstrap estimates and chain
diagnostics for each replicate. The default is 400 paired refits. Set
`CONI_BOOTSTRAP_REPS` to a smaller value for a trial run.
