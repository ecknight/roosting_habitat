# roosting_habitat
Common nighthawk roosting habitat selection across the annual cycle

Run `05.Covariates-hr.R` from the repository root to wait for landscape exports,
download the CSVs into `Interim/GEE/`, and import them. The
download step uses read-only Google Drive access and may prompt for sign-in.
Use the same Google account as Earth Engine. Rerunning with the same
`Interim/CONIMCP_Landscape.csv` reuses matching exports and validated downloads.
Task submission and monitoring run in a separate Python process with the
existing Earth Engine credentials. Set `EARTHENGINE_PROJECT` only if you need
to override the project associated with those credentials.

The script is set to `resume.only <- TRUE` for the current run. Source it in
RStudio with the same availability CSV to continue downloading without
submitting jobs. Set `resume.only <- FALSE` when you want to submit missing jobs.

After regenerating the local and landscape covariate CSVs, run
`06.DiscreteChoice.R` and then `07.TestPredictions.R` from the repository root.
The selection models use JAGS and the R packages `rjags` and `coda`.

`Results/PredictionContrasts.csv` reports posterior intervals for the seasonal
contrasts within each scale. `Results/PredictionScaleBootstrap.csv` reports
percentile intervals from paired bird resampling for the scale comparison.
`Results/PredictionTests.RData` also retains the bootstrap estimates and chain
diagnostics for each replicate. The default is 400 paired refits. Set
`CONI_BOOTSTRAP_REPS` to a smaller value for a trial run.
