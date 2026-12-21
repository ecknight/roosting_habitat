selection.seasons <- c("Breed", "FallMig", "Winter", "SpringMig")
selection.scales <- c("pt", "hr")
selection.covs <- c("evi", "tree", "alan", "water", "crop")

selection.model <- "
model {
  for (k in 1:ncov) {
    tau[k] ~ dgamma(10, 10)
    sigma[k] <- 1 / sqrt(tau[k])
    for (s in 1:nseason) {
      mu[s,k] ~ dnorm(0, 0.01)
    }
    for (b in 1:nbird) {
      offset[b,k] ~ dnorm(0, tau[k])
      for (s in 1:nseason) {
        beta[b,s,k] <- mu[s,k] + offset[b,k]
      }
    }
  }
  for (i in 1:nset) {
    for (j in 1:nchoice) {
      eta[i,j] <- inprod(beta[bird[i],season[i],1:ncov], x[i,j,1:ncov])
      weight[i,j] <- exp(eta[i,j] - max(eta[i,1:nchoice]))
      p[i,j] <- weight[i,j] / sum(weight[i,1:nchoice])
    }
    chosen[i] ~ dcat(p[i,1:nchoice])
    simulated[i] ~ dcat(p[i,1:nchoice])
    # Observed minus replicated Brier score for this choice set.
    discrepancy[i] <- 2 * (p[i,simulated[i]] - p[i,chosen[i]])
  }
  bpv <- sum(discrepancy[1:nset])
}"

read_selection_data <- function() {
  read_scale <- function(path, scale) {
    data <- read.csv(path) |>
      dplyr::select(PinpointID, ptID, Season, used, hmi, dplyr::all_of(selection.covs))
    data$scale <- scale
    data
  }
  data <- dplyr::bind_rows(read_scale("Interim/Covariates_local.csv", "pt"),
                          read_scale("Interim/Covariates_landscape.csv", "hr"))
  if (any(!is.finite(as.matrix(data[selection.covs])))) {
    stop("Selection covariates must be finite.")
  }
  to_unit_range <- function(x) {
    limits <- range(x)
    if (diff(limits) == 0) stop("Cannot rescale a constant selection covariate.")
    (x - limits[1]) / diff(limits)
  }
  data$alan <- to_unit_range(log(data$alan - min(data$alan) + 0.001))
  data$evi <- to_unit_range(data$evi)
  data
}

selection_input <- function(data, scale) {
  data <- data[data$scale == scale, ]
  missing <- setdiff(selection.seasons, data$Season)
  if (length(missing)) stop("Missing choice sets at scale ", scale, ": ", paste(missing, collapse = ", "))
  if (anyNA(data[c("ptID", "PinpointID", "Season", "used")]) ||
      !all(data$Season %in% selection.seasons) || !all(data$used %in% 0:1)) {
    stop("Invalid choice-set identifiers, season, or used flag at scale ", scale)
  }
  data <- data[order(data$ptID), ]
  sets <- dplyr::summarise(dplyr::group_by(data, ptID),
    choices = dplyr::n(), used.count = sum(used),
    birds = dplyr::n_distinct(PinpointID), seasons = dplyr::n_distinct(Season),
    .groups = "drop"
  )
  if (any(sets$choices != 21L | sets$used.count != 1L | sets$birds != 1L | sets$seasons != 1L)) {
    stop("Expected one bird, one season, one used point, and 20 available points per set at scale ", scale)
  }
  starts <- seq.int(1L, nrow(data), by = 21L)
  bird <- match(data$PinpointID[starts], unique(data$PinpointID))
  ncov <- length(selection.covs)
  x <- array(NA_real_, dim = c(length(starts), 21L, ncov))
  for (k in seq_len(ncov)) {
    x[, , k] <- matrix(data[[selection.covs[k]]], ncol = 21L, byrow = TRUE)
  }
  list(x = x, chosen = max.col(matrix(data$used, ncol = 21L, byrow = TRUE)),
       bird = bird, season = match(data$Season[starts], selection.seasons),
       nset = length(starts), nchoice = 21L, nbird = length(unique(bird)),
       nseason = length(selection.seasons), ncov = ncov)
}

fit_selection <- function(input, burnin = 50000L, samples = 200000L, thin = 50L,
                          chains = 3L, diagnostics = TRUE) {
  connection <- textConnection(selection.model)
  on.exit(close(connection))
  seeds <- sample.int(.Machine$integer.max, chains)
  inits <- lapply(seeds, function(seed) list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = seed))
  model <- rjags::jags.model(connection, input, inits = inits, n.chains = chains, quiet = TRUE)
  update(model, burnin, progress.bar = "none")
  parameters <- if (diagnostics) c("mu", "sigma", "bpv") else "mu"
  rjags::coda.samples(model, parameters, samples, thin = thin, progress.bar = "none")
}

selection_draws <- function(fit, scale) {
  draws <- as.matrix(fit)
  coefficients <- expand.grid(season = selection.seasons, cov = selection.covs,
                              stringsAsFactors = FALSE)
  parameters <- paste0("mu[", match(coefficients$season, selection.seasons), ",",
                       match(coefficients$cov, selection.covs), "]")
  tibble::tibble(draw = rep(seq_len(nrow(draws)), times = nrow(coefficients)),
                 beta = rep(paste0("beta", match(coefficients$cov, selection.covs)), each = nrow(draws)),
                 season = rep(coefficients$season, each = nrow(draws)),
                 cov = rep(coefficients$cov, each = nrow(draws)),
                 scale = scale, value = as.vector(draws[, parameters, drop = FALSE]))
}

selection_rhat <- function(fit) {
  population <- grep("^(mu|sigma)", colnames(fit[[1]]))
  coda::gelman.diag(fit[, population, drop = FALSE],
                    autoburnin = FALSE, multivariate = FALSE)$psrf[, 1]
}
