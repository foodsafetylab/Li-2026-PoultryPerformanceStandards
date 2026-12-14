library(readxl)
library(parallel)
library(plyr)
library(dplyr)
library(MASS)
library(BAS)
library(Rmpfr)
library(data.table)
library(beepr)


serotype_probabilities <- readxl::read_xlsx("Serotype_Probabilities.xlsx", sheet = "Sheet1")
tuenis_submodel_parameters <- readxl::read_xlsx("Tuenis_Submodel_Parameters_updated.xlsx", sheet = "Sheet1")
serotype_equivalents <- readxl::read_xlsx("Serotype_Equivalents_updated.xlsx", sheet = "Sheet1")


pr_ill_from_dose <- function(dose, alpha, beta) {
  return(1-(1+(dose/beta))^(-alpha))
}

# Mean, standard error and a confidence interval computed ACROSS SIMULATIONS.
# The per-simulation values are strongly right-skewed, because mean P(ill) is
# driven by rare high-dose servings (roughly one dominant serving per 160,000
# iterations). A percentile bootstrap is therefore used instead of
# mean +/- 1.96*SE, which would be unreliable at the usual 10 simulations.
# Interpretation: this is Monte Carlo sampling error only. It does NOT include
# parameter or model uncertainty.
# n_boot matches the value used in QMRA scenario runs/scripts/compile.R so that
# intervals reported from either route are computed identically.
summarise_across_simulations <- function(values, confidence = 0.95, n_boot = 20000) {
  empty <- c(mean = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, n = 0)
  if (is.null(values)) return(empty)
  values <- values[is.finite(values)]
  n <- length(values)
  if (n == 0) return(empty)
  if (n == 1) return(c(mean = values[1], se = NA_real_, lower = NA_real_, upper = NA_real_, n = 1))
  alpha <- (1 - confidence) / 2
  # Use a private RNG stream so the caller's random state is left untouched and
  # the intervals are reproducible from one call to the next.
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    saved_random_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", saved_random_seed, envir = .GlobalEnv), add = TRUE)
  }
  set.seed(20240910, "Mersenne-Twister")
  bootstrap_means <- replicate(n_boot, mean(sample(values, n, replace = TRUE)))
  c(mean  = mean(values),
    se    = stats::sd(values) / sqrt(n),
    lower = unname(stats::quantile(bootstrap_means, alpha)),
    upper = unname(stats::quantile(bootstrap_means, 1 - alpha)),
    n     = n)
}

get_table_values <- function(full_results_table, confidence = 0.95) {

  # Bootstrap each column once and cache the result. Previously mean, lower and
  # upper each re-ran the same bootstrap, tripling the work for no benefit.
  summary_cache <- new.env(parent = emptyenv())
  summarise_column_set <- function(column_names, set_name) {
    cached <- summary_cache[[set_name]]
    if (!is.null(cached)) return(cached)
    result <- t(vapply(column_names, function(column_name) {
      summarise_across_simulations(full_results_table[[column_name]], confidence)
    }, numeric(5)))
    assign(set_name, result, envir = summary_cache)
    result
  }
  # One summary statistic for each of 18 scenario/threshold combinations
  summarise_columns <- function(column_names, statistic) {
    set_name <- deparse(substitute(column_names))
    unname(summarise_column_set(column_names, set_name)[, statistic])
  }

  proportion_columns <- c(
    "proportion_noncompliant_with_mc_1",
    "proportion_noncompliant_with_mc_2",
    "proportion_noncompliant_with_mc_3",
    "proportion_compliant_with_mc_1",
    "proportion_compliant_with_mc_2",
    "proportion_compliant_with_mc_3",
    "proportion_noncompliant_with_mc_1_inclusion_list",
    "proportion_noncompliant_with_mc_2_inclusion_list",
    "proportion_noncompliant_with_mc_3_inclusion_list",
    "proportion_noncompliant_with_mc_1_or_inclusion_list",
    "proportion_noncompliant_with_mc_2_or_inclusion_list",
    "proportion_noncompliant_with_mc_3_or_inclusion_list",
    "proportion_noncompliant_with_mc_1_exclusion_list",
    "proportion_noncompliant_with_mc_2_exclusion_list",
    "proportion_noncompliant_with_mc_3_exclusion_list",
    "proportion_noncompliant_with_mc_1_not_exclusion_list",
    "proportion_noncompliant_with_mc_2_not_exclusion_list",
    "proportion_noncompliant_with_mc_3_not_exclusion_list"
  )

  servings_columns <- c(
    "number_of_servings_mc_1_noncompliant",
    "number_of_servings_mc_2_noncompliant",
    "number_of_servings_mc_3_noncompliant",
    "number_of_servings_mc_1_compliant",
    "number_of_servings_mc_2_compliant",
    "number_of_servings_mc_3_compliant",
    "number_of_servings_mc_1_noncompliant_and_from_inclusion_list",
    "number_of_servings_mc_2_noncompliant_and_from_inclusion_list",
    "number_of_servings_mc_3_noncompliant_and_from_inclusion_list",
    "number_of_servings_mc_1_noncompliant_or_from_inclusion_list",
    "number_of_servings_mc_2_noncompliant_or_from_inclusion_list",
    "number_of_servings_mc_3_noncompliant_or_from_inclusion_list",
    "number_of_servings_mc_1_noncompliant_and_from_exclusion_list",
    "number_of_servings_mc_2_noncompliant_and_from_exclusion_list",
    "number_of_servings_mc_3_noncompliant_and_from_exclusion_list",
    "number_of_servings_mc_1_noncompliant_and_from_not_exclusion_list",
    "number_of_servings_mc_2_noncompliant_and_from_not_exclusion_list",
    "number_of_servings_mc_3_noncompliant_and_from_not_exclusion_list"
  )

  p_ill_columns <- c(
    "pr_ill_from_noncompliant_1_product_mean",
    "pr_ill_from_noncompliant_2_product_mean",
    "pr_ill_from_noncompliant_3_product_mean",
    "pr_ill_from_compliant_1_product_mean",
    "pr_ill_from_compliant_2_product_mean",
    "pr_ill_from_compliant_3_product_mean",
    "pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_mean",
    "pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_mean",
    "pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_mean",
    "pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_mean",
    "pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_mean",
    "pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_mean",
    "pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_mean",
    "pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_mean",
    "pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_mean",
    "pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_mean",
    "pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_mean",
    "pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_mean"
  )

  illness_proportion_columns <- c(
    "illness_proportion_mc_1_noncompliant",
    "illness_proportion_mc_2_noncompliant",
    "illness_proportion_mc_3_noncompliant",
    "illness_proportion_mc_1_compliant",
    "illness_proportion_mc_2_compliant",
    "illness_proportion_mc_3_compliant",
    "illness_proportion_from_inclusion_list_and_level_based_mc_1_noncompliant",
    "illness_proportion_from_inclusion_list_and_level_based_mc_2_noncompliant",
    "illness_proportion_from_inclusion_list_and_level_based_mc_3_noncompliant",
    "illness_proportion_from_inclusion_list_or_level_based_mc_1_noncompliant",
    "illness_proportion_from_inclusion_list_or_level_based_mc_2_noncompliant",
    "illness_proportion_from_inclusion_list_or_level_based_mc_3_noncompliant",
    "illness_proportion_from_exclusion_list_and_level_based_mc_1_noncompliant",
    "illness_proportion_from_exclusion_list_and_level_based_mc_2_noncompliant",
    "illness_proportion_from_exclusion_list_and_level_based_mc_3_noncompliant",
    "illness_proportion_from_not_exclusion_list_and_level_based_mc_1_noncompliant",
    "illness_proportion_from_not_exclusion_list_and_level_based_mc_2_noncompliant",
    "illness_proportion_from_not_exclusion_list_and_level_based_mc_3_noncompliant"
  )

  # Headline probability of illness per serving. Model mode 3 (Teunis) carries
  # it in tdr_mean_pr_ill; modes 1 and 2 use the Beta-Poisson overall_pr_ill.
  # Reading it from simulation_type avoids reporting the NaN that
  # overall_pr_ill_mean holds in mode 3 runs.
  model_mode_used <- full_results_table$simulation_type[1]
  illness_column <- if (!is.na(model_mode_used) && model_mode_used == 3) {
    "tdr_mean_pr_ill"
  } else {
    "overall_pr_ill_mean"
  }
  illness_per_serving <- summarise_across_simulations(full_results_table[[illness_column]], confidence)
  annual_illnesses    <- summarise_across_simulations(full_results_table$annual_predicted_illnesses, confidence)
  overall_pr_ill      <- summarise_across_simulations(full_results_table$overall_pr_ill_mean, confidence)

  specific_table <- data.frame(
    scenario = c(rep(c("Over the level threshold", "Under the level threshold", "Inclusion list&over the level threshold", "Inclusion list|over the level threshold", "Exclusion&over the level threshold", "No Exclusion&over the level threshold"), each=3)),
    threshold = rep(
      c(
        mean(full_results_table$microbial_threshold_1),
        mean(full_results_table$microbial_threshold_2),
        mean(full_results_table$microbial_threshold_3)
      ),
      6
    ),
    proportion_meeting_product_characteristic       = summarise_columns(proportion_columns, "mean"),
    proportion_meeting_product_characteristic_lower = summarise_columns(proportion_columns, "lower"),
    proportion_meeting_product_characteristic_upper = summarise_columns(proportion_columns, "upper"),

    number_of_servings_meeting_product_characteristic       = summarise_columns(servings_columns, "mean"),
    number_of_servings_meeting_product_characteristic_lower = summarise_columns(servings_columns, "lower"),
    number_of_servings_meeting_product_characteristic_upper = summarise_columns(servings_columns, "upper"),

    average_p_ill       = summarise_columns(p_ill_columns, "mean"),
    average_p_ill_lower = summarise_columns(p_ill_columns, "lower"),
    average_p_ill_upper = summarise_columns(p_ill_columns, "upper"),

    annual_predicted_illnesses       = annual_illnesses[["mean"]],
    annual_predicted_illnesses_lower = annual_illnesses[["lower"]],
    annual_predicted_illnesses_upper = annual_illnesses[["upper"]],

    illness_proportion_from_characterized_product       = summarise_columns(illness_proportion_columns, "mean"),
    illness_proportion_from_characterized_product_lower = summarise_columns(illness_proportion_columns, "lower"),
    illness_proportion_from_characterized_product_upper = summarise_columns(illness_proportion_columns, "upper"),

    overall_pr_ill_mean = overall_pr_ill[["mean"]],

    # Predicted illnesses per serving, with Monte Carlo confidence interval
    predicted_illnesses_per_serving       = illness_per_serving[["mean"]],
    predicted_illnesses_per_serving_lower = illness_per_serving[["lower"]],
    predicted_illnesses_per_serving_upper = illness_per_serving[["upper"]],
    predicted_illnesses_per_serving_se    = illness_per_serving[["se"]],

    # Same quantity in the units usually reported
    illnesses_per_million_servings       = illness_per_serving[["mean"]]  * 1e6,
    illnesses_per_million_servings_lower = illness_per_serving[["lower"]] * 1e6,
    illnesses_per_million_servings_upper = illness_per_serving[["upper"]] * 1e6,

    # Provenance, so a saved table is self-explanatory
    illness_source_column = illness_column,
    confidence_level      = confidence,
    n_simulations         = illness_per_serving[["n"]],
    stringsAsFactors = FALSE
  )
  return(specific_table)
}

save_model_run <- function(model_output, path) {
  # fwrite is ~20-50x faster than write.csv and gzips on the fly when the
  # path ends in .gz, which keeps the outputs/ folder much smaller.
  data.table::fwrite(model_output, path, row.names = FALSE)
}

# Shrink a raw per-iteration run table before it is written to disk. Only the
# saved copy is affected -- every number used for the aggregated results is
# still computed at full precision from the untouched in-memory table.
#
# columns:
#   "all"     keep all 105 columns (the original behaviour)
#   "lean"    drop the 31 *_log10 columns; each is exactly log10() of a column
#             that is still saved, so nothing is lost
#   "minimal" keep only the model inputs, the compliance flags and the summary
#             probabilities; the per-scenario pr_ill_from_* columns are the
#             same value routed into a compliant/noncompliant slot by those
#             flags, so they can be rebuilt if ever needed
# digits: round to this many significant digits before writing. Full-precision
#   doubles carry ~17 digits of incompressible noise; 7 is far beyond what any
#   Monte Carlo estimate supports and roughly halves the gzipped size again.
prepare_runs_for_saving <- function(model_runs_tidy, columns = "lean", digits = 7) {
  all_columns <- names(model_runs_tidy)
  keep <- switch(
    columns,
    all = all_columns,
    lean = grep("_log10$", all_columns, value = TRUE, invert = TRUE),
    minimal = grep("^(pr_ill_from_|.*_log10$)", all_columns, value = TRUE, invert = TRUE),
    stop("save_runs_columns must be one of \"all\", \"lean\" or \"minimal\"")
  )
  # Subsetting columns returns a fresh table, so the rounding below never
  # touches the table the statistics are calculated from.
  runs_to_save <- model_runs_tidy[, keep, with = FALSE]
  if (!is.null(digits)) {
    for (column in keep) {
      if (is.double(runs_to_save[[column]])) {
        data.table::set(runs_to_save, j = column, value = signif(runs_to_save[[column]], digits))
      }
    }
  }
  return(runs_to_save)
}


teunis_dose_response <- local({

  # Cache of eigen-decompositions, keyed by covariance matrix. MASS::mvrnorm
  # calls eigen() on every invocation, but these 2x2 matrices are fixed per
  # serotype, so the decomposition is computed once and reused. The arithmetic
  # below reproduces mvrnorm exactly -- same rnorm draws in the same order, same
  # matrix product -- so results are bit-identical.
  eigen_cache <- new.env(parent = emptyenv())

  mvrnorm_cached <- function(n, mu, Sigma, cache_key) {
    transform <- eigen_cache[[cache_key]]
    if (is.null(transform)) {
      p <- length(mu)
      eigen_decomposition <- eigen(Sigma, symmetric = TRUE)
      eigenvalues <- eigen_decomposition$values
      if (!all(eigenvalues >= -1e-6 * abs(eigenvalues[1L]))) {
        stop("'Sigma' is not positive definite")
      }
      transform <- eigen_decomposition$vectors %*% diag(sqrt(pmax(eigenvalues, 0)), p)
      assign(cache_key, transform, envir = eigen_cache)
    }
    p <- length(mu)
    X <- matrix(stats::rnorm(p * n), n)
    X <- drop(mu) + transform %*% t(X)
    if (n == 1) drop(X) else t(X)
  }

  function(sample_size, sample_serotype, tuenis_submodel_parameters, serotype_equivalents, dose=1, debug=FALSE, fixed_param_key=NULL) {
  # fixed_param_key: when supplied (the simulation index), the two bivariate
  # normal draws below become a deterministic function of (simulation, serotype)
  # instead of being redrawn every iteration. That turns the Teunis parameters
  # from a per-serving variability term into a per-simulation UNCERTAINTY term,
  # which is what a 2-D design requires. The main RNG stream is saved and
  # restored around each draw, so every other draw -- concentration, serotype,
  # attenuation, portion -- keeps its original sequence and the common random
  # numbers that pair scenarios are preserved.
  .seed_on <- function(offset) {
    if (is.null(fixed_param_key)) return(NULL)
    old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
    set.seed(as.integer(fixed_param_key) * 100L + as.integer(tdr_parameter_row) * 10L + offset)
    old
  }
  .seed_off <- function(old) {
    if (is.null(fixed_param_key)) return(invisible(NULL))
    if (is.null(old)) { if (exists(".Random.seed", .GlobalEnv)) rm(".Random.seed", envir=.GlobalEnv) }
    else assign(".Random.seed", old, envir=.GlobalEnv)
    invisible(NULL)
  }
  equivalent_serotype_row <- which(serotype_equivalents$selected_serotype==sample_serotype)
  if (length(equivalent_serotype_row) > 0) {
    if (debug==TRUE) {
      print(paste0("Matched Serotype: ", sample_serotype)) 
    }
    equivalent_serotype <- serotype_equivalents$teunis_equivalent[equivalent_serotype_row]
    tdr_parameter_row <- which(tuenis_submodel_parameters$serotype==equivalent_serotype)
  } else {
    if (debug==TRUE) {
      print(paste0("No Matched Serotype")) 
    }
    
    if (sample_serotype %in% c("Typhimurium", "Enteritidis", "I 4,[5],12:i:-")){ #check if got randomly assigned or matched
        equivalent_serotype <- c("Enteritidis", "Typhimurium")[sample(2,1)]
      }else if(sample_serotype %in% c("Heidelberg", "Infantis", "Other Strains", "Kentucky")){
        equivalent_serotype <- c("Anatum")
          }else{
            equivalent_serotype <- c("Anatum", "Enteritidis", "Typhimurium")[sample(3,1)]
          }
      tdr_parameter_row <- which(tuenis_submodel_parameters$serotype==equivalent_serotype)
      
    if (debug==TRUE) {
      print(paste0("Randomly chose: ", equivalent_serotype)) 
    }
  }
  
  sample_1_mean_vector <- c(tuenis_submodel_parameters$sample_1_mean_vector_1[tdr_parameter_row], tuenis_submodel_parameters$sample_1_mean_vector_2[tdr_parameter_row])
  if (debug==TRUE) {
    print(paste0("sample_1_mean_vector: "))
    print(sample_1_mean_vector)
  }
  sample_1_covariance_matrix <- base::matrix(
    c(
      c(
        tuenis_submodel_parameters$sample_1_covariance_matrix_1[tdr_parameter_row],
        tuenis_submodel_parameters$sample_1_covariance_matrix_2[tdr_parameter_row],
        tuenis_submodel_parameters$sample_1_covariance_matrix_3[tdr_parameter_row],
        tuenis_submodel_parameters$sample_1_covariance_matrix_4[tdr_parameter_row]
        )
      ),
    ncol = 2
    )
  if (debug==TRUE) {
    print(paste0("sample_1_covariance_matrix: "))
    print(sample_1_covariance_matrix)
  }
  sample_2_mean_vector <- c(tuenis_submodel_parameters$sample_2_mean_vector_1[tdr_parameter_row], tuenis_submodel_parameters$sample_2_mean_vector_2[tdr_parameter_row])
  if (debug==TRUE) {
    print(paste0("sample_2_mean_vector: "))
    print(sample_2_mean_vector)
  }
  sample_2_covariance_matrix <- base::matrix(
    c(
      c(
        tuenis_submodel_parameters$sample_2_covariance_matrix_1[tdr_parameter_row],
        tuenis_submodel_parameters$sample_2_covariance_matrix_2[tdr_parameter_row],
        tuenis_submodel_parameters$sample_2_covariance_matrix_3[tdr_parameter_row],
        tuenis_submodel_parameters$sample_2_covariance_matrix_4[tdr_parameter_row]
        )
      ),
    ncol = 2
    )
  if (debug==TRUE) {
    print(paste0("sample_2_covariance_matrix: "))
    print(sample_2_covariance_matrix)
  }
  # Infection ----
  # Create bivariate normal distribution
  # Same draw as MASS::mvrnorm, but the eigen-decomposition of the covariance
  # matrix is cached per serotype instead of being recomputed every iteration.
  .old <- .seed_on(1L)
  alpha_beta <- mvrnorm_cached(sample_size, sample_1_mean_vector,
                               sample_1_covariance_matrix,
                               paste0("s1_", tdr_parameter_row))
  .seed_off(.old)
  w1 <- alpha_beta[1]
  z1 <- alpha_beta[2]
  u1 <- exp(w1)/(1+exp(w1))
  v1 <- exp(z1)
  a <- u1*v1
  b <- v1-a
  # Calulate Probability of infection with hypergeometric model 
  # infection_vector <- numeric(sample_size)
  # for(i in 1:sample_size) {
  #   infection_vector[i] <- 1-BAS::hypergeometric1F1(a[i], a[i]+b[i], -dose, log=FALSE)
  # }
  infection_vector <- 1-BAS::hypergeometric1F1(a, a+b, -dose, log=FALSE)
  p_fix <- FALSE
  
  # If dose is too small use natural log to return a non-zero value which can be forced to higher precision
  if (infection_vector == 0) {
    infection_vector <- as.numeric(1-exp(mpfr(BAS::hypergeometric1F1(a, a+b, -dose, log=TRUE), 100)))
  }
  
  if (infection_vector <= 0) {
    infection_vector <- 1E-20
    p_fix <- TRUE
  }
  
  # Create bivariate normal distribution
  .old <- .seed_on(2L)
  gamma_eta <- mvrnorm_cached(sample_size, sample_2_mean_vector,
                              sample_2_covariance_matrix,
                              paste0("s2_", tdr_parameter_row))
  .seed_off(.old)
  # Calculate P(ill given inf) using beta-poisson model
  w2 <- gamma_eta[1]
  z2 <- gamma_eta[2]
  u2 <- exp(w2)/(1+exp(w2))
  v2 <- exp(z2)
  r <- u2*v2
  n <- v2-r
  # Calculate conditional illness using beta-poisson model
  # conditional_illness <- numeric(sample_size)
  # for (i in 1:sample_size) {
  #   conditional_illness[i] <- 1-((1+(dose/n[i]))^(-r[i]))
  # }
  # conditional_illness <- 1-((1+(dose/n))^(-r))
  # The direct form 1-(1+x)^(-r) cancels catastrophically for small x and returns
  # exactly 0, which is why 360-bit Rmpfr arithmetic was used here. The identity
  # 1-(1+x)^(-r) = -expm1(-r*log1p(x)) is stable in ordinary double precision:
  # checked against the mpfr version over 400 (r, x) pairs spanning 24 orders of
  # magnitude, maximum relative difference 2.2e-16 = one double epsilon, and it
  # is ~1670x faster (mpfr S4 construction was ~55% of total model runtime).
  conditional_illness <- -expm1(-r * log1p(dose/n))
  
  output <- list(
    equivalent_serotype=equivalent_serotype,
    sample_size=sample_size,
    dose=dose,
    w1=w1,
    z1=z1,
    u1=u1,
    v1=v1,
    a=a,
    b=b,
    w2=w2,
    z2=z2,
    u2=u2,
    v2=v2,
    r=r,
    n=n,
    mean_infection_vector=(infection_vector),
    mean_conditional_illness=(conditional_illness),
    mean_pr_ill=(infection_vector*conditional_illness)
  )
  return(output)
  }
})

poultry_model_clustered <- function(total_iterations, total_simulations, cores=detectCores(), model_mode, serotype_probabilities, serotype_equivalents, salmonella_mean, salmonella_st_dev, attenuation_input, inclusion_list_input, exclusion_list_input, scaling_factor, product_consumed_per_individual_per_day_mean, product_consumed_per_individual_per_day_st_dev, annual_servings, teunis_dose_response, tuenis_submodel_parameters, pr_ill_from_dose, poultry_model, save_runs=TRUE, compress_runs=TRUE, save_runs_columns="lean", save_runs_digits=7, use_attenuation=TRUE, use_scaling_factor=TRUE, comment="", level_quantile=NULL,
                                     pr_ill_probs=NULL, pr_ill_hist_breaks=NULL, fix_tdr_params=FALSE, crn_variability=FALSE) {
  print(paste0("started at: ", format(Sys.time(), "%Y-%m-%d %H-%M-%S")))
  print(paste0("total_iterations=",total_iterations))
  print(paste0("total_simulations=",total_simulations))
  print(paste0("cores=",cores))
  date_time <- format(Sys.time(), "%Y-%m-%d-%H-%M-%S_")
  input_check <- TRUE
  if (cores>detectCores()) {
    cores <- detectCores()
  } else if (cores<1) {
    cores <- 1
  }
  
  if (is.na(as.integer(model_mode))) {
    print("Model mode error!")
    input_check <- FALSE
  } else if (as.integer(model_mode>3)) {
    print("Model mode error!")
    input_check <- FALSE
  } else if (as.integer(model_mode<1)) {
    print("Model mode error!")
    input_check <- FALSE
  }
  
  if (comment!="") {
    comment <- paste0(comment, "_")  
  }
  
  if (input_check==TRUE) {
    # Start the worker cluster once and reuse it for every simulation; spinning
    # one up per simulation costs several seconds each time and buys nothing.
    cl <- makeCluster(cores)
    on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
    if (model_mode==3) {
      clusterEvalQ(cl, c(library(MASS),library(BAS),library(Rmpfr)))
    }
    # Accumulators for the pooled P(ill) distribution over ALL iterations.
    # A histogram on a fixed log10 grid is pooled exactly across simulations,
    # which a set of per-simulation quantiles cannot be; per-simulation
    # quantiles are kept alongside it so both views are available. Storage is a
    # single counts vector plus one small matrix, not the raw draws.
    pooled_counts <- if (!is.null(pr_ill_hist_breaks))
                       numeric(length(pr_ill_hist_breaks) - 1) else NULL
    pooled_n <- 0; pooled_n_below <- 0; pooled_n_above <- 0
    pooled_min <- Inf; pooled_max <- -Inf
    per_sim_q <- if (!is.null(pr_ill_probs))
                   matrix(NA_real_, total_simulations, length(pr_ill_probs),
                          dimnames = list(NULL, paste0("q", pr_ill_probs * 100))) else NULL

    i <- 1
    while(i <= total_simulations) {
      #add seed "i" in model_runs
      model_runs <- parLapply(cl, 1:total_iterations, poultry_model, total_iterations, i, model_mode, serotype_probabilities, serotype_equivalents, salmonella_mean, salmonella_st_dev, attenuation_input, inclusion_list_input, exclusion_list_input, scaling_factor,  product_consumed_per_individual_per_day_mean, product_consumed_per_individual_per_day_st_dev, teunis_dose_response, tuenis_submodel_parameters, pr_ill_from_dose, use_attenuation, use_scaling_factor, level_quantile, fix_tdr_params, crn_variability)
      
      model_runs_tidy <- data.table::rbindlist(model_runs)
      rm(model_runs)
      gc()
      # unique() removed: single_run carries iteration=i, and i is unique across
      # 1:total_iterations, so no two rows can ever be duplicates (verified: it
      # removed 0 rows). Skipping it avoids a full 105-column copy of the table.
      stopifnot(!anyDuplicated(model_runs_tidy$iteration))
      
      if (any(model_runs_tidy$tdr_mean_pr_ill <= 0) & model_mode == 3) {
        model_runs_tidy_errors <- model_runs_tidy[which(model_runs_tidy$tdr_mean_pr_ill <= 0),]
        model_runs_tidy_clean <- model_runs_tidy[which(model_runs_tidy$tdr_mean_pr_ill > 0),]
        tdr_errors <- TRUE
      } else {
        tdr_errors <- FALSE
      }
      
      if (save_runs == TRUE) {
        # One gzipped file per simulation. The _errors/_clean splits are just
        # subsets of this file (tdr_mean_pr_ill <= 0 vs > 0), so writing them
        # separately tripled the file count for no extra information.
        save_model_run(prepare_runs_for_saving(model_runs_tidy, save_runs_columns, save_runs_digits), paste0(getwd(), "/outputs/", paste0(date_time, comment, "M", model_mode, "_", as.character(sprintf("%.0E", total_iterations)),"_", i , "_of_", total_simulations, ".csv", ifelse(compress_runs, ".gz", ""))))
      }
      
      if (tdr_errors) {
        model_runs_tidy <- model_runs_tidy_clean
      }

      # Pooled + per-simulation P(ill) distribution over this simulation's
      # iterations. Uses the same vector that feeds tdr_mean_pr_ill.
      if (!is.null(pr_ill_probs) || !is.null(pr_ill_hist_breaks)) {
        v_pi <- model_runs_tidy$tdr_mean_pr_ill
        v_pi <- v_pi[is.finite(v_pi) & v_pi > 0]
        if (length(v_pi)) {
          if (!is.null(pr_ill_probs)) {
            per_sim_q[i, ] <- unname(quantile(v_pi, probs = pr_ill_probs, na.rm = TRUE))
          }
          if (!is.null(pr_ill_hist_breaks)) {
            lv <- log10(v_pi)
            pooled_n_below <- pooled_n_below + sum(lv <  pr_ill_hist_breaks[1])
            pooled_n_above <- pooled_n_above + sum(lv >= pr_ill_hist_breaks[length(pr_ill_hist_breaks)])
            inb <- lv >= pr_ill_hist_breaks[1] &
                   lv <  pr_ill_hist_breaks[length(pr_ill_hist_breaks)]
            if (any(inb)) {
              idx <- .bincode(lv[inb], pr_ill_hist_breaks, right = FALSE, include.lowest = TRUE)
              pooled_counts <- pooled_counts + tabulate(idx, nbins = length(pooled_counts))
            }
            pooled_min <- min(pooled_min, min(lv)); pooled_max <- max(pooled_max, max(lv))
          }
          pooled_n <- pooled_n + length(v_pi)
        }
      }

      # Replace denominator with Tuenis-based mean if using Tuenis calculations
      if (model_mode == 3) {
        baseline <- mean(model_runs_tidy$tdr_mean_pr_ill, na.rm = TRUE)
      } else {
        baseline <- mean(model_runs_tidy$overall_pr_ill, na.rm = TRUE)
      }
      simulation_run <- data.frame(
        simulation_number = i,
        simulation_type = model_mode,
        microbial_threshold_1 = mean(model_runs_tidy$microbial_threshold_1),
        microbial_threshold_2 = mean(model_runs_tidy$microbial_threshold_2),
        microbial_threshold_3 = mean(model_runs_tidy$microbial_threshold_3),
        scaling_factor = mean(model_runs_tidy$scaling_factor),
        attenuation_value = mean(model_runs_tidy$attenuation_value),
        # Baseline/Overall Pr Ill
        overall_pr_ill_mean = mean(model_runs_tidy$overall_pr_ill, na.rm = TRUE),
        overall_pr_ill_5th = quantile(model_runs_tidy$overall_pr_ill, probs = 0.05, na.rm = TRUE),
        overall_pr_ill_95th = quantile(model_runs_tidy$overall_pr_ill, probs = 0.95, na.rm = TRUE),
        # Baseline Log10
        overall_pr_ill_log10_mean = mean(model_runs_tidy$overall_pr_ill_log10, na.rm = TRUE),
        overall_pr_ill_log10_5th = quantile(model_runs_tidy$overall_pr_ill_log10, probs = 0.05, na.rm = TRUE),
        overall_pr_ill_log10_95th = quantile(model_runs_tidy$overall_pr_ill_log10, probs = 0.95, na.rm = TRUE),
        # Tuenis
        tdr_mean_infection_vector = mean(model_runs_tidy$tdr_mean_infection_vector, na.rm = TRUE),
        tdr_mean_conditional_illness = mean(model_runs_tidy$tdr_mean_conditional_illness, na.rm = TRUE),
        tdr_mean_pr_ill = mean(model_runs_tidy$tdr_mean_pr_ill, na.rm = TRUE),
        # T1 Proportions
        proportion_noncompliant_with_mc_1 = mean(model_runs_tidy$is_level_above_threshold_1, na.rm = TRUE), # Proportion above threshold level
        proportion_compliant_with_mc_1 = 1-mean(model_runs_tidy$is_level_above_threshold_1, na.rm = TRUE), # Proportion below threshold level
        proportion_noncompliant_with_mc_1_inclusion_list = mean(model_runs_tidy$is_level_above_threshold_1_and_from_inclusion_list, na.rm = TRUE), # Proportion above threshold level, and serotype on inclusion list
        proportion_noncompliant_with_mc_1_or_inclusion_list = mean(model_runs_tidy$is_level_above_threshold_1_or_from_inclusion_list, na.rm = TRUE), # Proportion above threshold level, or serotype on inclusion list
        proportion_noncompliant_with_mc_1_exclusion_list = mean(model_runs_tidy$is_level_above_threshold_1_and_from_exclusion_list, na.rm = TRUE), # Proportion Typhimurium - Possible Vaccine Strain&over level threshold
        proportion_noncompliant_with_mc_1_not_exclusion_list = mean(model_runs_tidy$is_serotype_above_threshold_1_and_from_not_exclusion_list, na.rm = TRUE), # Proportion not Typhimurim-Vaccine&over the level threshold
        # T1+Compliant/P(ill) from Level under the threshold
        pr_ill_from_compliant_1_product_mean = mean(model_runs_tidy$pr_ill_from_compliant_1_product, na.rm = TRUE),
        pr_ill_from_compliant_1_product_5th = quantile(model_runs_tidy$pr_ill_from_compliant_1_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_compliant_1_product_95th = quantile(model_runs_tidy$pr_ill_from_compliant_1_product, probs = 0.95, na.rm = TRUE),
        # T1+Compliant Log10
        pr_ill_from_compliant_1_product_log10_mean = mean(model_runs_tidy$pr_ill_from_compliant_1_product_log10, na.rm = TRUE),
        pr_ill_from_compliant_1_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_compliant_1_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_compliant_1_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_compliant_1_product_log10, probs = 0.95, na.rm = TRUE),
        # T1+Noncompliant/P(ill) from Level over the threshold
        pr_ill_from_noncompliant_1_product_mean = mean(model_runs_tidy$pr_ill_from_noncompliant_1_product, na.rm = TRUE),
        pr_ill_from_noncompliant_1_product_5th = quantile(model_runs_tidy$pr_ill_from_noncompliant_1_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_noncompliant_1_product_95th = quantile(model_runs_tidy$pr_ill_from_noncompliant_1_product, probs = 0.95, na.rm = TRUE),
        # T1+Noncompliant Log10
        pr_ill_from_noncompliant_1_product_log10_mean = mean(model_runs_tidy$pr_ill_from_noncompliant_1_product_log10, na.rm = TRUE),
        pr_ill_from_noncompliant_1_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_noncompliant_1_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_noncompliant_1_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_noncompliant_1_product_log10, probs = 0.95, na.rm = TRUE),
        # T1+Inclusion List+Compliant
        pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product, probs = 0.95, na.rm = TRUE),
        # T1+Inclusion List+Compliant Log10
        pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T1+Inclusion List+Noncompliant/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T1+Inclusion List+Noncompliant Log10/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),

        # T1|Inclusion List+Compliant
        pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product, probs = 0.95, na.rm = TRUE),
        # T1|Inclusion List+Compliant Log10
        pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T1|Inclusion List+Noncompliant/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T1|Inclusion List+Noncompliant Log10/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        
        # T1+Exclusion List+Compliant
        pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product, probs = 0.95, na.rm = TRUE),
        # T1+Exclusion List+Compliant Log10
        pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T1+Exclusion List+Noncompliant
        pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T1+Exclusion List+Noncompliant Log10
        pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T1+Not Exclusion List+Compliant
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product, probs = 0.95, na.rm = TRUE),
        # T1+Not Exclusion List+Compliant Log10
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T1+Not Exclusion List+Noncompliant/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T1+Not Exclusion List+Noncompliant Log10/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        
        # T2 Proportions
        proportion_noncompliant_with_mc_2 = mean(model_runs_tidy$is_level_above_threshold_2, na.rm = TRUE), # Proportion above threshold level
        proportion_compliant_with_mc_2 = 1-mean(model_runs_tidy$is_level_above_threshold_2, na.rm = TRUE), # Proportion below threshold level
        proportion_noncompliant_with_mc_2_inclusion_list = mean(model_runs_tidy$is_level_above_threshold_2_and_from_inclusion_list, na.rm = TRUE), # Proportion above threshold level, and serotype on inclusion list
        proportion_noncompliant_with_mc_2_or_inclusion_list = mean(model_runs_tidy$is_level_above_threshold_2_or_from_inclusion_list, na.rm = TRUE), # Proportion above threshold level, or serotype on inclusion list
        proportion_noncompliant_with_mc_2_exclusion_list = mean(model_runs_tidy$is_level_above_threshold_2_and_from_exclusion_list, na.rm = TRUE), # Proportion Typhimurium - Possible Vaccine Strain&over level threshold
        proportion_noncompliant_with_mc_2_not_exclusion_list = mean(model_runs_tidy$is_serotype_above_threshold_2_and_from_not_exclusion_list, na.rm = TRUE), # Proportion not Typhimurim-Vaccine&over the level threshold
        # T2+Compliant/P(ill) from Level under the threshold
        pr_ill_from_compliant_2_product_mean = mean(model_runs_tidy$pr_ill_from_compliant_2_product, na.rm = TRUE),
        pr_ill_from_compliant_2_product_5th = quantile(model_runs_tidy$pr_ill_from_compliant_2_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_compliant_2_product_95th = quantile(model_runs_tidy$pr_ill_from_compliant_2_product, probs = 0.95, na.rm = TRUE),
        # T2+Compliant Log10
        pr_ill_from_compliant_2_product_log10_mean = mean(model_runs_tidy$pr_ill_from_compliant_2_product_log10, na.rm = TRUE),
        pr_ill_from_compliant_2_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_compliant_2_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_compliant_2_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_compliant_2_product_log10, probs = 0.95, na.rm = TRUE),
        # T2+Noncompliant/P(ill) from Level over the threshold
        pr_ill_from_noncompliant_2_product_mean = mean(model_runs_tidy$pr_ill_from_noncompliant_2_product, na.rm = TRUE),
        pr_ill_from_noncompliant_2_product_5th = quantile(model_runs_tidy$pr_ill_from_noncompliant_2_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_noncompliant_2_product_95th = quantile(model_runs_tidy$pr_ill_from_noncompliant_2_product, probs = 0.95, na.rm = TRUE),
        # T2+Noncompliant Log10
        pr_ill_from_noncompliant_2_product_log10_mean = mean(model_runs_tidy$pr_ill_from_noncompliant_2_product_log10, na.rm = TRUE),
        pr_ill_from_noncompliant_2_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_noncompliant_2_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_noncompliant_2_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_noncompliant_2_product_log10, probs = 0.95, na.rm = TRUE),
        # T2+Inclusion List+Compliant
        pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product, probs = 0.95, na.rm = TRUE),
        # T2+Inclusion List+Compliant Log10
        pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T2+Inclusion List+Noncompliant/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T2+Inclusion List+Noncompliant Log10/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),

        # T2|Inclusion List+Compliant
        pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product, probs = 0.95, na.rm = TRUE),
        # T2|Inclusion List+Compliant Log10
        pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T2|Inclusion List+Noncompliant/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T2|Inclusion List+Noncompliant Log10/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        
        # T2+Exclusion List+Compliant
        pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product, probs = 0.95, na.rm = TRUE),
        # T2+Exclusion List+Compliant Log10
        pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T2+Exclusion List+Noncompliant/P(ill) from Serotype Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T2+Exclusion List+Noncompliant Log10/P(ill) from Serotype Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T2+Not Exclusion List+Compliant
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product, probs = 0.95, na.rm = TRUE),
        # T2+Not Exclusion List+Compliant Log10
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T2+Not Exclusion List+Noncompliant/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T2+Not Exclusion List+Noncompliant Log10/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        
        # T3 Proportions
        proportion_noncompliant_with_mc_3 = mean(model_runs_tidy$is_level_above_threshold_3, na.rm = TRUE), # Proportion above threshold level
        proportion_compliant_with_mc_3 = 1-mean(model_runs_tidy$is_level_above_threshold_3, na.rm = TRUE), # Proportion below threshold level
        proportion_noncompliant_with_mc_3_inclusion_list = mean(model_runs_tidy$is_level_above_threshold_3_and_from_inclusion_list, na.rm = TRUE), # Proportion above threshold level, and serotype on inclusion list
        proportion_noncompliant_with_mc_3_or_inclusion_list = mean(model_runs_tidy$is_level_above_threshold_3_or_from_inclusion_list, na.rm = TRUE), # Proportion above threshold level, or serotype on inclusion list
        proportion_noncompliant_with_mc_3_exclusion_list = mean(model_runs_tidy$is_level_above_threshold_3_and_from_exclusion_list, na.rm = TRUE), # Proportion Typhimurium - Possible Vaccine Strain&over level threshold
        proportion_noncompliant_with_mc_3_not_exclusion_list = mean(model_runs_tidy$is_serotype_above_threshold_3_and_from_not_exclusion_list, na.rm = TRUE), # Proportion not Typhimurim-Vaccine&over the level threshold
        # T3+Compliant/P(ill) from Level under the threshold
        pr_ill_from_compliant_3_product_mean = mean(model_runs_tidy$pr_ill_from_compliant_3_product, na.rm = TRUE),
        pr_ill_from_compliant_3_product_5th = quantile(model_runs_tidy$pr_ill_from_compliant_3_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_compliant_3_product_95th = quantile(model_runs_tidy$pr_ill_from_compliant_3_product, probs = 0.95, na.rm = TRUE),
        # T3+Compliant Log10
        pr_ill_from_compliant_3_product_log10_mean = mean(model_runs_tidy$pr_ill_from_compliant_3_product_log10, na.rm = TRUE),
        pr_ill_from_compliant_3_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_compliant_3_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_compliant_3_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_compliant_3_product_log10, probs = 0.95, na.rm = TRUE),
        # T3+Noncompliant/P(ill) from Level over the threshold
        pr_ill_from_noncompliant_3_product_mean = mean(model_runs_tidy$pr_ill_from_noncompliant_3_product, na.rm = TRUE),
        pr_ill_from_noncompliant_3_product_5th = quantile(model_runs_tidy$pr_ill_from_noncompliant_3_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_noncompliant_3_product_95th = quantile(model_runs_tidy$pr_ill_from_noncompliant_3_product, probs = 0.95, na.rm = TRUE),
        # T3+Noncompliant Log10
        pr_ill_from_noncompliant_3_product_log10_mean = mean(model_runs_tidy$pr_ill_from_noncompliant_3_product_log10, na.rm = TRUE),
        pr_ill_from_noncompliant_3_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_noncompliant_3_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_noncompliant_3_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_noncompliant_3_product_log10, probs = 0.95, na.rm = TRUE),
        # T3+Inclusion List+Compliant
        pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product, probs = 0.95, na.rm = TRUE),
        # T3+Inclusion List+Compliant Log10
        pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T3+Inclusion List+Noncompliant/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T3+Inclusion List+Noncompliant Log10/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),

        # T3|Inclusion List+Compliant
        pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product, probs = 0.95, na.rm = TRUE),
        # T2|Inclusion List+Compliant Log10
        pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T2|Inclusion List+Noncompliant/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T2|Inclusion List+Noncompliant Log10/P(ill) from Inclusion list & level over the threshold
        pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        
        
        # T3+Exclusion List+Compliant
        pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product, probs = 0.95, na.rm = TRUE),
        # T3+Exclusion List+Compliant Log10
        pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T3+Exclusion List+Noncompliant/P(ill) from Serotype Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T3+Exclusion List+Noncompliant Log10/P(ill) from Serotype Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T3+Not Exclusion List+Compliant
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product, probs = 0.95, na.rm = TRUE),
        # T3+Not Exclusion List+Compliant Log10
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10, probs = 0.95, na.rm = TRUE),
        # T3+Not Exclusion List+Noncompliant/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product, probs = 0.95, na.rm = TRUE),
        # T3+Not Exclusion List+Noncompliant Log10/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10_mean = mean(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10_5th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10, probs = 0.05, na.rm = TRUE),
        pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10_95th = quantile(model_runs_tidy$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10, probs = 0.95, na.rm = TRUE),
        # Risk
        no_threshold_mean_relative_risk = baseline/baseline,
        stringsAsFactors=FALSE
      )
      simulation_run$pr_ill_from_compliant_1_product_mean_relative_risk <- simulation_run$pr_ill_from_compliant_1_product_mean/baseline
      simulation_run$pr_ill_from_compliant_2_product_mean_relative_risk <- simulation_run$pr_ill_from_compliant_2_product_mean/baseline
      simulation_run$pr_ill_from_compliant_3_product_mean_relative_risk <- simulation_run$pr_ill_from_compliant_3_product_mean/baseline
      # P(ill) from Level over the threshold-Relative Risk
      simulation_run$pr_ill_from_noncompliant_1_product_mean_relative_risk <- simulation_run$pr_ill_from_noncompliant_1_product_mean/baseline
      simulation_run$pr_ill_from_noncompliant_2_product_mean_relative_risk <- simulation_run$pr_ill_from_noncompliant_2_product_mean/baseline
      simulation_run$pr_ill_from_noncompliant_3_product_mean_relative_risk <- simulation_run$pr_ill_from_noncompliant_3_product_mean/baseline
      # P(ill) from Inclusion list & level over the threshold-Relative Risk
      simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_mean/baseline
      simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_mean/baseline
      simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_mean/baseline
      # P(ill) from Inclusion list | level over the threshold-Relative Risk
      simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_mean/baseline
      simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_mean/baseline
      simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_mean/baseline
      # P(ill) from Not Exclusion List+Compliant
      simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_relative_risk <- simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_mean/baseline
      simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_relative_risk <- simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_mean/baseline
      simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_relative_risk <- simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_mean/baseline
      # P(ill) from Not Exclusion List+Noncompliant
      simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_mean/baseline
      simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_mean/baseline
      simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_relative_risk <- simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_mean/baseline
      
      simulation_run$annual_servings <- annual_servings
      simulation_run$annual_predicted_illnesses <- annual_servings*baseline
      
      # Over the level threshold
      simulation_run$number_of_servings_mc_1_noncompliant <- annual_servings*simulation_run$proportion_noncompliant_with_mc_1
      simulation_run$number_of_servings_mc_2_noncompliant <- annual_servings*simulation_run$proportion_noncompliant_with_mc_2
      simulation_run$number_of_servings_mc_3_noncompliant <- annual_servings*simulation_run$proportion_noncompliant_with_mc_3
      # Under the level threshold
      simulation_run$number_of_servings_mc_1_compliant <- annual_servings*simulation_run$proportion_compliant_with_mc_1
      simulation_run$number_of_servings_mc_2_compliant <- annual_servings*simulation_run$proportion_compliant_with_mc_2
      simulation_run$number_of_servings_mc_3_compliant <- annual_servings*simulation_run$proportion_compliant_with_mc_3
      # Inclusion list&over the level threshold
      simulation_run$number_of_servings_mc_1_noncompliant_and_from_inclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_1_inclusion_list
      simulation_run$number_of_servings_mc_2_noncompliant_and_from_inclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_2_inclusion_list
      simulation_run$number_of_servings_mc_3_noncompliant_and_from_inclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_3_inclusion_list
      # Inclusion list|over the level threshold
      simulation_run$number_of_servings_mc_1_noncompliant_or_from_inclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_1_or_inclusion_list
      simulation_run$number_of_servings_mc_2_noncompliant_or_from_inclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_2_or_inclusion_list
      simulation_run$number_of_servings_mc_3_noncompliant_or_from_inclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_3_or_inclusion_list
      # Typhimurim-Vaccine&over the level threshold
      simulation_run$number_of_servings_mc_1_noncompliant_and_from_exclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_1_exclusion_list
      simulation_run$number_of_servings_mc_2_noncompliant_and_from_exclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_2_exclusion_list
      simulation_run$number_of_servings_mc_3_noncompliant_and_from_exclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_3_exclusion_list
      # Not-Typhimurium-Vaccine&over the level threshold
      simulation_run$number_of_servings_mc_1_noncompliant_and_from_not_exclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_1_not_exclusion_list
      simulation_run$number_of_servings_mc_2_noncompliant_and_from_not_exclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_2_not_exclusion_list
      simulation_run$number_of_servings_mc_3_noncompliant_and_from_not_exclusion_list <- annual_servings*simulation_run$proportion_noncompliant_with_mc_3_not_exclusion_list
      # illness proportion from the product characterized (relative risk)
      # Over the level threshold
      simulation_run$illness_proportion_mc_1_noncompliant <- simulation_run$number_of_servings_mc_1_noncompliant*simulation_run$pr_ill_from_noncompliant_1_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_mc_2_noncompliant <- simulation_run$number_of_servings_mc_2_noncompliant*simulation_run$pr_ill_from_noncompliant_2_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_mc_3_noncompliant <- simulation_run$number_of_servings_mc_3_noncompliant*simulation_run$pr_ill_from_noncompliant_3_product_mean/simulation_run$annual_predicted_illnesses
      # Under the level threshold
      simulation_run$illness_proportion_mc_1_compliant <- simulation_run$number_of_servings_mc_1_compliant*simulation_run$pr_ill_from_compliant_1_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_mc_2_compliant <- simulation_run$number_of_servings_mc_2_compliant*simulation_run$pr_ill_from_compliant_2_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_mc_3_compliant <- simulation_run$number_of_servings_mc_3_compliant*simulation_run$pr_ill_from_compliant_3_product_mean/simulation_run$annual_predicted_illnesses
      # Inclusion list&over the level threshold
      simulation_run$illness_proportion_from_inclusion_list_and_level_based_mc_1_noncompliant <- simulation_run$number_of_servings_mc_1_noncompliant_and_from_inclusion_list*simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_inclusion_list_and_level_based_mc_2_noncompliant <- simulation_run$number_of_servings_mc_2_noncompliant_and_from_inclusion_list*simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_inclusion_list_and_level_based_mc_3_noncompliant <- simulation_run$number_of_servings_mc_3_noncompliant_and_from_inclusion_list*simulation_run$pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      # Inclusion list|over the level threshold
      simulation_run$illness_proportion_from_inclusion_list_or_level_based_mc_1_noncompliant <- simulation_run$number_of_servings_mc_1_noncompliant_or_from_inclusion_list*simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_inclusion_list_or_level_based_mc_2_noncompliant <- simulation_run$number_of_servings_mc_2_noncompliant_or_from_inclusion_list*simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_inclusion_list_or_level_based_mc_3_noncompliant <- simulation_run$number_of_servings_mc_3_noncompliant_or_from_inclusion_list*simulation_run$pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      # Typhimurim-Vaccine&over the level threshold
      simulation_run$illness_proportion_from_exclusion_list_and_level_based_mc_1_noncompliant <- simulation_run$number_of_servings_mc_1_noncompliant_and_from_exclusion_list*simulation_run$pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_exclusion_list_and_level_based_mc_2_noncompliant <- simulation_run$number_of_servings_mc_2_noncompliant_and_from_exclusion_list*simulation_run$pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_exclusion_list_and_level_based_mc_3_noncompliant <- simulation_run$number_of_servings_mc_3_noncompliant_and_from_exclusion_list*simulation_run$pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      # Not-Typhimurium-Vaccine&over the level threshold
      simulation_run$illness_proportion_from_not_exclusion_list_and_level_based_mc_1_noncompliant <- simulation_run$number_of_servings_mc_1_noncompliant_and_from_not_exclusion_list*simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_not_exclusion_list_and_level_based_mc_2_noncompliant <- simulation_run$number_of_servings_mc_2_noncompliant_and_from_not_exclusion_list*simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      simulation_run$illness_proportion_from_not_exclusion_list_and_level_based_mc_3_noncompliant <- simulation_run$number_of_servings_mc_3_noncompliant_and_from_not_exclusion_list*simulation_run$pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_mean/simulation_run$annual_predicted_illnesses
      if (i==1) {
        results <- simulation_run
      } else {
        results <- base::rbind(results, simulation_run)
      }
      print(paste0(i, " of ", total_simulations))
      i <- i+1
    }
    stopCluster(cl)
    rownames(results) <- seq(1, dim(results)[1])
    print(paste0("finished at: ", format(Sys.time(), "%Y-%m-%d %H-%M-%S")))
    if (!is.null(pr_ill_probs) || !is.null(pr_ill_hist_breaks)) {
      attr(results, "pr_ill_pooled") <- list(
        breaks = pr_ill_hist_breaks, counts = pooled_counts,
        n = pooled_n, n_below = pooled_n_below, n_above = pooled_n_above,
        log10_min = pooled_min, log10_max = pooled_max,
        probs = pr_ill_probs, per_sim = per_sim_q)
    }
    results_subset <- get_table_values(results)
    save_model_run(results_subset, paste0(getwd(), "/outputs/", paste0(date_time, comment, "M", model_mode, "_", as.character(sprintf("%.0E", total_iterations)),"_", "results_subset", ".csv"))) 
    return(results)
  } else {
    print("Input failure, model not run")
  }
}


poultry_model <- local({

  # any(grepl(serotype, list)) ran a regex match on every iteration. The serotype
  # set and the inclusion/exclusion lists are fixed for a run, so each answer is
  # computed once and reused. grepl is deterministic, so this is exactly
  # equivalent -- including the substring behaviour that lets "Typhimurium"
  # match the list entry "Typhimurium - Possible Vaccine Strain".
  membership_cache <- new.env(parent = emptyenv())

  serotype_matches_list <- function(serotype, target_list) {
    cache_key <- paste0(serotype, "\r", paste(target_list, collapse = "\r"))
    cached <- membership_cache[[cache_key]]
    if (!is.null(cached)) return(cached)
    result <- any(grepl(serotype, target_list))
    assign(cache_key, result, envir = membership_cache)
    result
  }

  function(i, total_iterations, simulation_batch, model_mode, serotype_probabilities, serotype_equivalents, salmonella_mean, salmonella_st_dev, attenuation_input, inclusion_list_input, exclusion_list_input, scaling_factor, product_consumed_per_individual_per_day_mean, product_consumed_per_individual_per_day_st_dev, teunis_dose_response, tuenis_submodel_parameters, pr_ill_from_dose, use_attenuation=TRUE, use_scaling_factor=TRUE, level_quantile=NULL, fix_tdr_params=FALSE, crn_variability=FALSE) {
  if (crn_variability) {
    # identical variability stream in every simulation (paired design)
    set.seed(i, "Mersenne-Twister")
  } else {
    set.seed(i+(total_iterations*(simulation_batch-1)), "Mersenne-Twister")
  }
  microbial_threshold <- list(T1=1/30*400/1814, T2=10*400/1814, T3=100*400/1814)
  #change for Communited turkey LOD is 1/325 #change for chicken parts LOD is 1/30*400/1814 for cfu/g
  serotype_inclusion_list <- inclusion_list_input  
  serotype_exclusion_list <- exclusion_list_input 
  # Salmonella Levels - From Censored Data Fit ----
  # Draw one standard normal, then map it through the chosen distribution's
  # quantile function. For the normal this is exactly rnorm(1, mean, sd) --
  # qnorm(pnorm(z), mu, sd) == mu + sd*z to machine precision -- so existing
  # results are unchanged. Because a single rnorm draw is consumed either way,
  # the RNG stream is identical across distributions, which means every
  # candidate sees the same PERCENTILE serving on the same iteration and the
  # comparisons between them are paired.
  standard_normal_draw <- rnorm(1)
  salmonella_serving_level <- if (is.null(level_quantile)) {
    qnorm(pnorm(standard_normal_draw), salmonella_mean, salmonella_st_dev)
  } else {
    level_quantile(standard_normal_draw)      # Williams & Ebel at al. 2012
  }
  # Salmonella Serotype ----
  serotype_in_serving <- serotype_probabilities$Serotype[sample(seq_len(nrow(serotype_probabilities)), 1, prob = serotype_probabilities$Probability)]
  # Product Standard Module ----
  ## Level-based Standard ----
  salmonella_level_in_serving <- 10^salmonella_serving_level
  # T1
  if (salmonella_level_in_serving > microbial_threshold$T1) {
    is_level_above_threshold_1 <- TRUE
  } else {
    is_level_above_threshold_1 <- FALSE
  }
  # T2
  if (salmonella_level_in_serving > microbial_threshold$T2) {
    is_level_above_threshold_2 <- TRUE
  } else {
    is_level_above_threshold_2 <- FALSE
  }
  # T3
  if (salmonella_level_in_serving > microbial_threshold$T3) {
    is_level_above_threshold_3 <- TRUE
  } else {
    is_level_above_threshold_3 <- FALSE
  }
  ## Serotype-based Standard ----
  # Inclusion List
  is_serotype_on_inclusion_list <- serotype_matches_list(serotype_in_serving, serotype_inclusion_list) # Is serotype on Inclusion List
  is_level_above_threshold_1_and_from_inclusion_list <- as.logical(is_level_above_threshold_1*is_serotype_on_inclusion_list) # Is level above threshold AND from inclusion list subtype?
  is_level_above_threshold_2_and_from_inclusion_list <- as.logical(is_level_above_threshold_2*is_serotype_on_inclusion_list) # Is level above threshold AND from inclusion list subtype?
  is_level_above_threshold_3_and_from_inclusion_list <- as.logical(is_level_above_threshold_3*is_serotype_on_inclusion_list) # Is level above threshold AND from inclusion list subtype?
  
  #OR Inclusion List 
  is_level_above_threshold_1_or_from_inclusion_list <- as.logical(is_level_above_threshold_1|is_level_above_threshold_1_and_from_inclusion_list) # Is level above threshold OR from inclusion list subtype(>LOD)?
  is_level_above_threshold_2_or_from_inclusion_list <- as.logical(is_level_above_threshold_2|is_level_above_threshold_1_and_from_inclusion_list) # Is level above threshold OR from inclusion list subtype(>LOD)?
  is_level_above_threshold_3_or_from_inclusion_list <- as.logical(is_level_above_threshold_3|is_level_above_threshold_1_and_from_inclusion_list) # Is level above threshold OR from inclusion list subtype(>LOD)?
  
  # Exclusion List
  is_serotype_on_exclusion_list <- serotype_matches_list(serotype_in_serving, serotype_exclusion_list) # Is serotype on Exclusion List(=Typhimurium - Possible Vaccine Strain)?
  is_level_above_threshold_1_and_from_exclusion_list <- as.logical(is_level_above_threshold_1*is_serotype_on_exclusion_list) # Is level above threshold AND serotype Typhimurium - Possible Vaccine Strain?
  is_level_above_threshold_2_and_from_exclusion_list <- as.logical(is_level_above_threshold_2*is_serotype_on_exclusion_list) # Is level above threshold AND serotype Typhimurium - Possible Vaccine Strain?
  is_level_above_threshold_3_and_from_exclusion_list <- as.logical(is_level_above_threshold_3*is_serotype_on_exclusion_list) # Is level above threshold AND serotype Typhimurium - Possible Vaccine Strain?

  is_serotype_not_on_exclusion_list <- !is_serotype_on_exclusion_list # Is serotype on Not Exclusion List(=Typhimurium - Possible Vaccine Strain)?
  is_serotype_above_threshold_1_and_from_not_exclusion_list <- as.logical(is_level_above_threshold_1*is_serotype_not_on_exclusion_list) # Is level above threshold AND from subtype not on exclusion list?
  is_serotype_above_threshold_2_and_from_not_exclusion_list <- as.logical(is_level_above_threshold_2*is_serotype_not_on_exclusion_list) # Is level above threshold AND from subtype not on exclusion list?
  is_serotype_above_threshold_3_and_from_not_exclusion_list <- as.logical(is_level_above_threshold_3*is_serotype_not_on_exclusion_list) # Is level above threshold AND from subtype not on exclusion list?

  # Consumption Module ----
  product_porition_size_log <- rnorm(1, product_consumed_per_individual_per_day_mean, product_consumed_per_individual_per_day_st_dev) # CDC 2016, Lambertini  et al. (2019)
  product_porition_size <- 10^product_porition_size_log
  ## Total Dose ----
  dose_in_one_raw_serving <- salmonella_level_in_serving*product_porition_size
  # T1
  if (is_level_above_threshold_1) {
    mc_threshold_1_compliant_dose <- NA
    mc_threshold_1_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    mc_threshold_1_compliant_dose <- dose_in_one_raw_serving
    mc_threshold_1_noncompliant_dose <- NA
  }
  # T1+Inclusion List
  if (is_level_above_threshold_1_and_from_inclusion_list) {
    inclusion_list_and_level_based_mc_1_compliant_dose <- NA
    inclusion_list_and_level_based_mc_1_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    inclusion_list_and_level_based_mc_1_compliant_dose <- dose_in_one_raw_serving
    inclusion_list_and_level_based_mc_1_noncompliant_dose <- NA
  }
  # T1|Inclusion List
  if (is_level_above_threshold_1_or_from_inclusion_list) {
    inclusion_list_or_level_based_mc_1_compliant_dose <- NA
    inclusion_list_or_level_based_mc_1_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    inclusion_list_or_level_based_mc_1_compliant_dose <- dose_in_one_raw_serving
    inclusion_list_or_level_based_mc_1_noncompliant_dose <- NA
  }
  # T1+Exclusion List
  if (is_level_above_threshold_1_and_from_exclusion_list) {
    exclusion_list_and_level_based_mc_1_compliant_dose <- NA
    exclusion_list_and_level_based_mc_1_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    exclusion_list_and_level_based_mc_1_compliant_dose <- dose_in_one_raw_serving
    exclusion_list_and_level_based_mc_1_noncompliant_dose <- NA
  }
  # T1+Not Exclusion List
  if (is_serotype_above_threshold_1_and_from_not_exclusion_list) {
    not_exclusion_list_and_level_based_mc_1_compliant_dose <- NA
    not_exclusion_list_and_level_based_mc_1_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    not_exclusion_list_and_level_based_mc_1_compliant_dose <- dose_in_one_raw_serving
    not_exclusion_list_and_level_based_mc_1_noncompliant_dose <- NA
  }
  
  # T2
  if (is_level_above_threshold_2) {
    mc_threshold_2_compliant_dose <- NA
    mc_threshold_2_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    mc_threshold_2_compliant_dose <- dose_in_one_raw_serving
    mc_threshold_2_noncompliant_dose <- NA
  }
  # T2+Inclusion List
  if (is_level_above_threshold_2_and_from_inclusion_list) {
    inclusion_list_and_level_based_mc_2_compliant_dose <- NA
    inclusion_list_and_level_based_mc_2_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    inclusion_list_and_level_based_mc_2_compliant_dose <- dose_in_one_raw_serving
    inclusion_list_and_level_based_mc_2_noncompliant_dose <- NA
  }
  # T2|Inclusion List
  if (is_level_above_threshold_2_or_from_inclusion_list) {
    inclusion_list_or_level_based_mc_2_compliant_dose <- NA
    inclusion_list_or_level_based_mc_2_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    inclusion_list_or_level_based_mc_2_compliant_dose <- dose_in_one_raw_serving
    inclusion_list_or_level_based_mc_2_noncompliant_dose <- NA
  }
  # T2+Exclusion List
  if (is_level_above_threshold_2_and_from_exclusion_list) {
    exclusion_list_and_level_based_mc_2_compliant_dose <- NA
    exclusion_list_and_level_based_mc_2_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    exclusion_list_and_level_based_mc_2_compliant_dose <- dose_in_one_raw_serving
    exclusion_list_and_level_based_mc_2_noncompliant_dose <- NA
  }
  # T2+Not Exclusion List
  if (is_serotype_above_threshold_2_and_from_not_exclusion_list) {
    not_exclusion_list_and_level_based_mc_2_compliant_dose <- NA
    not_exclusion_list_and_level_based_mc_2_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    not_exclusion_list_and_level_based_mc_2_compliant_dose <- dose_in_one_raw_serving
    not_exclusion_list_and_level_based_mc_2_noncompliant_dose <- NA
  }
  # T3
  if (is_level_above_threshold_3) {
    mc_threshold_3_compliant_dose <- NA
    mc_threshold_3_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    mc_threshold_3_compliant_dose <- dose_in_one_raw_serving
    mc_threshold_3_noncompliant_dose <- NA
  }
  # T3+Inclusion List
  if (is_level_above_threshold_3_and_from_inclusion_list) {
    inclusion_list_and_level_based_mc_3_compliant_dose <- NA
    inclusion_list_and_level_based_mc_3_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    inclusion_list_and_level_based_mc_3_compliant_dose <- dose_in_one_raw_serving
    inclusion_list_and_level_based_mc_3_noncompliant_dose <- NA
  }
  # T3|Inclusion List
  if (is_level_above_threshold_3_or_from_inclusion_list) {
    inclusion_list_or_level_based_mc_3_compliant_dose <- NA
    inclusion_list_or_level_based_mc_3_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    inclusion_list_or_level_based_mc_3_compliant_dose <- dose_in_one_raw_serving
    inclusion_list_or_level_based_mc_3_noncompliant_dose <- NA
  }
  # T3+Exclusion List
  if (is_level_above_threshold_3_and_from_exclusion_list) {
    exclusion_list_and_level_based_mc_3_compliant_dose <- NA
    exclusion_list_and_level_based_mc_3_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    exclusion_list_and_level_based_mc_3_compliant_dose <- dose_in_one_raw_serving
    exclusion_list_and_level_based_mc_3_noncompliant_dose <- NA
  }
  # T3+Not Exclusion List
  if (is_serotype_above_threshold_3_and_from_not_exclusion_list) {
    not_exclusion_list_and_level_based_mc_3_compliant_dose <- NA
    not_exclusion_list_and_level_based_mc_3_noncompliant_dose <- dose_in_one_raw_serving
  } else {
    not_exclusion_list_and_level_based_mc_3_compliant_dose <- dose_in_one_raw_serving
    not_exclusion_list_and_level_based_mc_3_noncompliant_dose <- NA
  }
  if (use_attenuation) {
    if (length(attenuation_input) == 2) {
      attenuation_value <- 10^rnorm(1, attenuation_input[1], attenuation_input[2])
    } else if (length(attenuation_input) == 1) {
      attenuation_value <- attenuation_input
    } else {
      attenuation_value <- 1
    }
  }else{
    attenuation_value <- 1
  }
  if (use_scaling_factor) {
    scaling_factor_final <- scaling_factor
  } else {
    scaling_factor_final <- 1
  }
  ## Dose with scaling factor ----
  dose_exposed_to_host_post_scaled <- scaling_factor_final*attenuation_value*dose_in_one_raw_serving
  
  # Dose Response Module ----
  if (model_mode==1) {
    # NOTE. WHO/FAO assume everyone infected gets ill (Pill|inf=1); and uses same Beta-Poisson, just lists variables as alpha and beta WHO/FAO (2002)
    whofao_alpha <- 0.1324
    whofao_beta <- 51.45
    serving_alpha <- whofao_alpha
    serving_beta <- whofao_beta
    tdr <- list(
      equivalent_serotype = NA,
      sample_size=NA,
      dose=NA,
      w1=NA,
      z1=NA,
      u1=NA,
      v1=NA,
      a=NA,
      b=NA,
      w2=NA,
      z2=NA,
      u2=NA,
      v2=NA,
      r=NA,
      n=NA,
      mean_infection_vector = NA,
      mean_conditional_illness = NA,
      mean_pr_ill = NA
    )
  } else if (model_mode==2) {
    # NOTE. WHO/FAO assume everyone infected gets ill (Pill|inf=1); and uses same Beta-Poisson, just lists variables as alpha and beta WHO/FAO (2002)
    whofao_alpha <- 0.1324
    whofao_beta <- 51.45
    # https://qmrawiki.org/experiments/salmonella-anatum
    anatum_alpha <- 0.318
    anatum_beta <- 4729.90
    if (serotype_in_serving=="Kentucky") {
      serving_alpha <- anatum_alpha
      serving_beta <- anatum_beta
    } else {
      serving_alpha <- whofao_alpha
      serving_beta <- whofao_beta
    }
    tdr <- list(
      equivalent_serotype = NA,
      sample_size=NA,
      dose=NA,
      w1=NA,
      z1=NA,
      u1=NA,
      v1=NA,
      a=NA,
      b=NA,
      w2=NA,
      z2=NA,
      u2=NA,
      v2=NA,
      r=NA,
      n=NA,
      mean_infection_vector = NA,
      mean_conditional_illness = NA,
      mean_pr_ill = NA
    )
  } else if (model_mode==3) {
    # Tuenis ----
    tdr <- teunis_dose_response(1, serotype_in_serving, tuenis_submodel_parameters, serotype_equivalents, dose_exposed_to_host_post_scaled,
                                fixed_param_key = if (fix_tdr_params) simulation_batch else NULL)
  }
  
  # T1+Compliant
  mc_threshold_1_compliant_dose_scaled <- scaling_factor_final*attenuation_value*mc_threshold_1_compliant_dose
  # T1+Noncompliant
  mc_threshold_1_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*mc_threshold_1_noncompliant_dose
  # T1+Inclusion List+Compliant
  inclusion_list_and_level_based_mc_1_compliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_and_level_based_mc_1_compliant_dose
  # T1+Inclusion List+Noncompliant
  inclusion_list_and_level_based_mc_1_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_and_level_based_mc_1_noncompliant_dose
  # T1orInclusion List+Compliant
  inclusion_list_or_level_based_mc_1_compliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_or_level_based_mc_1_compliant_dose
  # T1orInclusion List+Noncompliant
  inclusion_list_or_level_based_mc_1_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_or_level_based_mc_1_noncompliant_dose
  # T1+Exclusion List+Compliant
  exclusion_list_and_level_based_mc_1_compliant_dose_scaled <- scaling_factor_final*attenuation_value*exclusion_list_and_level_based_mc_1_compliant_dose
  # T1+Exclusion List+Noncompliant
  exclusion_list_and_level_based_mc_1_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*exclusion_list_and_level_based_mc_1_noncompliant_dose
  # T1+Not Exclusion List+Compliant
  not_exclusion_list_and_level_based_mc_1_compliant_dose_scaled <- scaling_factor_final*attenuation_value*not_exclusion_list_and_level_based_mc_1_compliant_dose
  # T1+Not Exclusion List+Noncompliant
  not_exclusion_list_and_level_based_mc_1_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*not_exclusion_list_and_level_based_mc_1_noncompliant_dose
  
  # T2+Compliant
  mc_threshold_2_compliant_dose_scaled <- scaling_factor_final*attenuation_value*mc_threshold_2_compliant_dose
  # T2+Noncompliant
  mc_threshold_2_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*mc_threshold_2_noncompliant_dose
  # T2+Inclusion List+Compliant
  inclusion_list_and_level_based_mc_2_compliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_and_level_based_mc_2_compliant_dose
  # T2+Inclusion List+Noncompliant
  inclusion_list_and_level_based_mc_2_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_and_level_based_mc_2_noncompliant_dose
  # T2orInclusion List+Compliant
  inclusion_list_or_level_based_mc_2_compliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_or_level_based_mc_2_compliant_dose
  # T2orInclusion List+Noncompliant
  inclusion_list_or_level_based_mc_2_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_or_level_based_mc_2_noncompliant_dose
  # T2+Exclusion List+Compliant
  exclusion_list_and_level_based_mc_2_compliant_dose_scaled <- scaling_factor_final*attenuation_value*exclusion_list_and_level_based_mc_2_compliant_dose
  # T2+Exclusion List+Noncompliant
  exclusion_list_and_level_based_mc_2_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*exclusion_list_and_level_based_mc_2_noncompliant_dose
  # T2+Not Exclusion List+Compliant
  not_exclusion_list_and_level_based_mc_2_compliant_dose_scaled <- scaling_factor_final*attenuation_value*not_exclusion_list_and_level_based_mc_2_compliant_dose
  # T2+Not Exclusion List+Noncompliant
  not_exclusion_list_and_level_based_mc_2_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*not_exclusion_list_and_level_based_mc_2_noncompliant_dose
  
  # T3+Compliant
  mc_threshold_3_compliant_dose_scaled <- scaling_factor_final*attenuation_value*mc_threshold_3_compliant_dose
  # T3+Noncompliant
  mc_threshold_3_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*mc_threshold_3_noncompliant_dose
  # T3+Inclusion List+Compliant
  inclusion_list_and_level_based_mc_3_compliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_and_level_based_mc_3_compliant_dose
  # T3+Inclusion List+Noncompliant
  inclusion_list_and_level_based_mc_3_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_and_level_based_mc_3_noncompliant_dose
  # T3orInclusion List+Compliant
  inclusion_list_or_level_based_mc_3_compliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_or_level_based_mc_3_compliant_dose
  # T3orInclusion List+Noncompliant
  inclusion_list_or_level_based_mc_3_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*inclusion_list_or_level_based_mc_3_noncompliant_dose
  # T3+Exclusion List+Compliant
  exclusion_list_and_level_based_mc_3_compliant_dose_scaled <- scaling_factor_final*attenuation_value*exclusion_list_and_level_based_mc_3_compliant_dose
  # T3+Exclusion List+Noncompliant
  exclusion_list_and_level_based_mc_3_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*exclusion_list_and_level_based_mc_3_noncompliant_dose
  # T3+Not Exclusion List+Compliant
  not_exclusion_list_and_level_based_mc_3_compliant_dose_scaled <- scaling_factor_final*attenuation_value*not_exclusion_list_and_level_based_mc_3_compliant_dose
  # T3+Not Exclusion List+Noncompliant
  not_exclusion_list_and_level_based_mc_3_noncompliant_dose_scaled <- scaling_factor_final*attenuation_value*not_exclusion_list_and_level_based_mc_3_noncompliant_dose
  
  ## Probability of illness calculated with no threshold (after scaling factor) ----
  if (model_mode==1 | model_mode==2) {
    overall_pr_ill <- pr_ill_from_dose(dose_exposed_to_host_post_scaled, serving_alpha, serving_beta) # M1 and M2
  } else {
    overall_pr_ill <- NA # M3 uses tdr$mean_pr_ill
  }
  overall_pr_ill_log10 <- log10(overall_pr_ill)
  ## Probability of Illness based on Microbial Compliance ----
  # T1+Compliant
  if (model_mode==3) {
    if (!is.na(mc_threshold_1_compliant_dose_scaled)) {
      pr_ill_from_compliant_1_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_compliant_1_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_compliant_1_product <- pr_ill_from_dose(mc_threshold_1_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_compliant_1_product_log10 <- log10(pr_ill_from_compliant_1_product)
  # T1+Noncompliant
  if (model_mode==3) {
    if (!is.na(mc_threshold_1_noncompliant_dose_scaled)) {
      pr_ill_from_noncompliant_1_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_noncompliant_1_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_noncompliant_1_product <- pr_ill_from_dose(mc_threshold_1_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_noncompliant_1_product_log10 <- log10(pr_ill_from_noncompliant_1_product)
  # T1+Inclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_and_level_based_mc_1_compliant_dose_scaled)) {
      pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product <- pr_ill_from_dose(inclusion_list_and_level_based_mc_1_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10 <- log10(pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product)
  # T1+Inclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_and_level_based_mc_1_noncompliant_dose_scaled)) {
      pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product <- pr_ill_from_dose(inclusion_list_and_level_based_mc_1_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10 <- log10(pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product)
 
    # T1orInclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_or_level_based_mc_1_compliant_dose_scaled)) {
      pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product <- pr_ill_from_dose(inclusion_list_or_level_based_mc_1_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10 <- log10(pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product)
  # T1orInclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_or_level_based_mc_1_noncompliant_dose_scaled)) {
      pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product <- pr_ill_from_dose(inclusion_list_or_level_based_mc_1_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10 <- log10(pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product)
  
  
  # T1+Exclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(exclusion_list_and_level_based_mc_1_compliant_dose_scaled)) {
      pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product <- pr_ill_from_dose(exclusion_list_and_level_based_mc_1_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10 <- log10(pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product)
  # T1+Exclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(exclusion_list_and_level_based_mc_1_noncompliant_dose_scaled)) {
      pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product <- pr_ill_from_dose(exclusion_list_and_level_based_mc_1_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10 <- log10(pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product)
  # T1+Not Exclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(not_exclusion_list_and_level_based_mc_1_compliant_dose_scaled)) {
      pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product <- pr_ill_from_dose(not_exclusion_list_and_level_based_mc_1_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10 <- log10(pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product)
  # T1+Not Exclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(not_exclusion_list_and_level_based_mc_1_noncompliant_dose_scaled)) {
      pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product <- pr_ill_from_dose(not_exclusion_list_and_level_based_mc_1_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10 <- log10(pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product)
  
  # T2+Compliant
  if (model_mode==3) {
    if (!is.na(mc_threshold_2_compliant_dose_scaled)) {
      pr_ill_from_compliant_2_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_compliant_2_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_compliant_2_product <- pr_ill_from_dose(mc_threshold_2_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_compliant_2_product_log10 <- log10(pr_ill_from_compliant_2_product)
  # T2+Noncompliant
  if (model_mode==3) {
    if (!is.na(mc_threshold_2_noncompliant_dose_scaled)) {
      pr_ill_from_noncompliant_2_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_noncompliant_2_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_noncompliant_2_product <- pr_ill_from_dose(mc_threshold_2_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_noncompliant_2_product_log10 <- log10(pr_ill_from_noncompliant_2_product)
  # T2+Inclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_and_level_based_mc_2_compliant_dose_scaled)) {
      pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product <- pr_ill_from_dose(inclusion_list_and_level_based_mc_2_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10 <- log10(pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product)
  # T2+Inclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_and_level_based_mc_2_noncompliant_dose_scaled)) {
      pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product <- pr_ill_from_dose(inclusion_list_and_level_based_mc_2_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10 <- log10(pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product)
  
  # T2orInclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_or_level_based_mc_2_compliant_dose_scaled)) {
      pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product <- pr_ill_from_dose(inclusion_list_or_level_based_mc_2_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10 <- log10(pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product)
  # T2orInclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_or_level_based_mc_2_noncompliant_dose_scaled)) {
      pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product <- pr_ill_from_dose(inclusion_list_or_level_based_mc_2_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10 <- log10(pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product)
  
  # T2+Exclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(exclusion_list_and_level_based_mc_2_compliant_dose_scaled)) {
      pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product <- pr_ill_from_dose(exclusion_list_and_level_based_mc_2_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10 <- log10(pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product)
  # T2+Exclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(exclusion_list_and_level_based_mc_2_noncompliant_dose_scaled)) {
      pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product <- pr_ill_from_dose(exclusion_list_and_level_based_mc_2_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10 <- log10(pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product)
  # T2+Not Exclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(not_exclusion_list_and_level_based_mc_2_compliant_dose_scaled)) {
      pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product <- pr_ill_from_dose(not_exclusion_list_and_level_based_mc_2_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10 <- log10(pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product)
  # T2+Not Exclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(not_exclusion_list_and_level_based_mc_2_noncompliant_dose_scaled)) {
      pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product <- pr_ill_from_dose(not_exclusion_list_and_level_based_mc_2_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10 <- log10(pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product)
  
  # T3+Compliant
  if (model_mode==3) {
    if (!is.na(mc_threshold_3_compliant_dose_scaled)) {
      pr_ill_from_compliant_3_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_compliant_3_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_compliant_3_product <- pr_ill_from_dose(mc_threshold_3_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_compliant_3_product_log10 <- log10(pr_ill_from_compliant_3_product)
  # T3+Noncompliant
  if (model_mode==3) {
    if (!is.na(mc_threshold_3_noncompliant_dose_scaled)) {
      pr_ill_from_noncompliant_3_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_noncompliant_3_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_noncompliant_3_product <- pr_ill_from_dose(mc_threshold_3_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_noncompliant_3_product_log10 <- log10(pr_ill_from_noncompliant_3_product)
  # T3+Inclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_and_level_based_mc_3_compliant_dose_scaled)) {
      pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product <- pr_ill_from_dose(inclusion_list_and_level_based_mc_3_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10 <- log10(pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product)
  # T3+Inclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_and_level_based_mc_3_noncompliant_dose_scaled)) {
      pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product <- pr_ill_from_dose(inclusion_list_and_level_based_mc_3_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10 <- log10(pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product)
    
    # T3orInclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_or_level_based_mc_3_compliant_dose_scaled)) {
      pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product <- pr_ill_from_dose(inclusion_list_or_level_based_mc_3_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10 <- log10(pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product)
  # T1orInclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(inclusion_list_or_level_based_mc_3_noncompliant_dose_scaled)) {
      pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product <- pr_ill_from_dose(inclusion_list_or_level_based_mc_3_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10 <- log10(pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product)
  
  # T3+Exclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(exclusion_list_and_level_based_mc_3_compliant_dose_scaled)) {
      pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product <- pr_ill_from_dose(exclusion_list_and_level_based_mc_3_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10 <- log10(pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product)
  # T3+Exclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(exclusion_list_and_level_based_mc_3_noncompliant_dose_scaled)) {
      pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product <- pr_ill_from_dose(exclusion_list_and_level_based_mc_3_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10 <- log10(pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product)
  # T3+Not Exclusion List+Compliant
  if (model_mode==3) {
    if (!is.na(not_exclusion_list_and_level_based_mc_3_compliant_dose_scaled)) {
      pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product <- pr_ill_from_dose(not_exclusion_list_and_level_based_mc_3_compliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10 <- log10(pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product)
  # T3+Not Exclusion List+Noncompliant
  if (model_mode==3) {
    if (!is.na(not_exclusion_list_and_level_based_mc_3_noncompliant_dose_scaled)) {
      pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product <- tdr$mean_pr_ill
    } else {
      pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product <- NA
    }
  } else {
    # M1 and M2
    pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product <- pr_ill_from_dose(not_exclusion_list_and_level_based_mc_3_noncompliant_dose_scaled, serving_alpha, serving_beta)
  }
  pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10 <- log10(pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product)
  
  
  single_run <- list(
    iteration=i,
    model_mode=model_mode,
    scaling_factor=scaling_factor_final,
    attenuation_value=attenuation_value,
    salmonella_serving_level=salmonella_serving_level,
    serotype_in_serving=serotype_in_serving,
    # Thresholds
    microbial_threshold_1=microbial_threshold$T1,
    microbial_threshold_2=microbial_threshold$T2,
    microbial_threshold_3=microbial_threshold$T3,
    # is_level_above_threshold
    is_level_above_threshold_1=is_level_above_threshold_1,
    is_level_above_threshold_2=is_level_above_threshold_2,
    is_level_above_threshold_3=is_level_above_threshold_3,
    # Inclusion List
    is_serotype_on_inclusion_list=is_serotype_on_inclusion_list,
    # Threshold+Inclusion List
    is_level_above_threshold_1_and_from_inclusion_list=is_level_above_threshold_1_and_from_inclusion_list,
    is_level_above_threshold_2_and_from_inclusion_list=is_level_above_threshold_2_and_from_inclusion_list,
    is_level_above_threshold_3_and_from_inclusion_list=is_level_above_threshold_3_and_from_inclusion_list,
    # Threshold|Inclusion List
    is_level_above_threshold_1_or_from_inclusion_list=is_level_above_threshold_1_or_from_inclusion_list,
    is_level_above_threshold_2_or_from_inclusion_list=is_level_above_threshold_2_or_from_inclusion_list,
    is_level_above_threshold_3_or_from_inclusion_list=is_level_above_threshold_3_or_from_inclusion_list,    
    # Threshold+Exclusion List
    is_level_above_threshold_1_and_from_exclusion_list=is_level_above_threshold_1_and_from_exclusion_list,
    is_level_above_threshold_2_and_from_exclusion_list=is_level_above_threshold_2_and_from_exclusion_list,
    is_level_above_threshold_3_and_from_exclusion_list=is_level_above_threshold_3_and_from_exclusion_list,
    # Threshold+Not Exclusion List
    is_serotype_above_threshold_1_and_from_not_exclusion_list=is_serotype_above_threshold_1_and_from_not_exclusion_list,
    is_serotype_above_threshold_2_and_from_not_exclusion_list=is_serotype_above_threshold_2_and_from_not_exclusion_list,
    is_serotype_above_threshold_3_and_from_not_exclusion_list=is_serotype_above_threshold_3_and_from_not_exclusion_list,
    
    overall_pr_ill=overall_pr_ill,
    # dose_response_scaled_log10
    overall_pr_ill_log10=overall_pr_ill_log10,
    # Pr(ill from T+Compliant)
    pr_ill_from_compliant_1_product=pr_ill_from_compliant_1_product,
    pr_ill_from_compliant_2_product=pr_ill_from_compliant_2_product,
    pr_ill_from_compliant_3_product=pr_ill_from_compliant_3_product,
    # Pr(ill from T+Compliant) Log10
    pr_ill_from_compliant_1_product_log10=pr_ill_from_compliant_1_product_log10,
    pr_ill_from_compliant_2_product_log10=pr_ill_from_compliant_2_product_log10,
    pr_ill_from_compliant_3_product_log10=pr_ill_from_compliant_3_product_log10,
    # Pr(ill from T+Noncompliant)
    pr_ill_from_noncompliant_1_product=pr_ill_from_noncompliant_1_product,
    pr_ill_from_noncompliant_2_product=pr_ill_from_noncompliant_2_product,
    pr_ill_from_noncompliant_3_product=pr_ill_from_noncompliant_3_product,
    # Pr(ill from T+Noncompliant) Log10
    pr_ill_from_noncompliant_1_product_log10=pr_ill_from_noncompliant_1_product_log10,
    pr_ill_from_noncompliant_2_product_log10=pr_ill_from_noncompliant_2_product_log10,
    pr_ill_from_noncompliant_3_product_log10=pr_ill_from_noncompliant_3_product_log10,
    # Pr(ill from T+Inclusion List+Compliant)
    pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product=pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product,
    pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product=pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product,
    pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product=pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product,
    # Pr(ill from T+Inclusion List+Compliant) Log10
    pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10=pr_ill_from_inclusion_list_and_level_based_mc_1_compliant_product_log10,
    pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10=pr_ill_from_inclusion_list_and_level_based_mc_2_compliant_product_log10,
    pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10=pr_ill_from_inclusion_list_and_level_based_mc_3_compliant_product_log10,
    # Pr(ill from T+Inclusion List+Noncompliant)
    pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product=pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product,
    pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product=pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product,
    pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product=pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product,
    # Pr(ill from T+Inclusion List+Noncompliant) Log10
    pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10=pr_ill_from_inclusion_list_and_level_based_mc_1_noncompliant_product_log10,
    pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10=pr_ill_from_inclusion_list_and_level_based_mc_2_noncompliant_product_log10,
    pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10=pr_ill_from_inclusion_list_and_level_based_mc_3_noncompliant_product_log10,
    # Pr(ill from T|Inclusion List+Compliant)
    pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product=pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product,
    pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product=pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product,
    pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product=pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product,
    # Pr(ill from T|Inclusion List+Compliant) Log10
    pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10=pr_ill_from_inclusion_list_or_level_based_mc_1_compliant_product_log10,
    pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10=pr_ill_from_inclusion_list_or_level_based_mc_2_compliant_product_log10,
    pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10=pr_ill_from_inclusion_list_or_level_based_mc_3_compliant_product_log10,
    # Pr(ill from T|Inclusion List+Noncompliant)
    pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product=pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product,
    pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product=pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product,
    pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product=pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product,
    # Pr(ill from T|Inclusion List+Noncompliant) Log10
    pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10=pr_ill_from_inclusion_list_or_level_based_mc_1_noncompliant_product_log10,
    pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10=pr_ill_from_inclusion_list_or_level_based_mc_2_noncompliant_product_log10,
    pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10=pr_ill_from_inclusion_list_or_level_based_mc_3_noncompliant_product_log10,  
    # Pr(ill from T+Exclusion List+Compliant)
    pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product=pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product,
    pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product=pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product,
    pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product=pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product,
    # Pr(ill from T+Exclusion List+Compliant) Log10
    pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10=pr_ill_from_exclusion_list_and_level_based_mc_1_compliant_product_log10,
    pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10=pr_ill_from_exclusion_list_and_level_based_mc_2_compliant_product_log10,
    pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10=pr_ill_from_exclusion_list_and_level_based_mc_3_compliant_product_log10,
    # Pr(ill from T+Exclusion List+Noncompliant)/P(ill) from Serotype Typhimurium - Possible Vaccine Strain & level over the threshold
    pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product=pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product,
    pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product=pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product,
    pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product=pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product,
    # Pr(ill from T+Exclusion List+Noncompliant) Log10/P(ill) from Serotype Typhimurium - Possible Vaccine Strain & level over the threshold
    pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10=pr_ill_from_exclusion_list_and_level_based_mc_1_noncompliant_product_log10,
    pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10=pr_ill_from_exclusion_list_and_level_based_mc_2_noncompliant_product_log10,
    pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10=pr_ill_from_exclusion_list_and_level_based_mc_3_noncompliant_product_log10,
    # Pr(ill from T+Not Exclusion List+Compliant)
    pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product=pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product,
    pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product=pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product,
    pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product=pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product,
    # Pr(ill from T+Not Exclusion List+Compliant) Log10
    pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10=pr_ill_from_not_exclusion_list_and_level_based_mc_1_compliant_product_log10,
    pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10=pr_ill_from_not_exclusion_list_and_level_based_mc_2_compliant_product_log10,
    pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10=pr_ill_from_not_exclusion_list_and_level_based_mc_3_compliant_product_log10,
    # Pr(ill from T+Not Exclusion List+Noncompliant)/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
    pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product=pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product,
    pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product=pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product,
    pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product=pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product,
    # Pr(ill from T+Not Exclusion List+Noncompliant) Log10/P(ill) from Serotype not Typhimurium - Possible Vaccine Strain & level over the threshold
    pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10=pr_ill_from_not_exclusion_list_and_level_based_mc_1_noncompliant_product_log10,
    pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10=pr_ill_from_not_exclusion_list_and_level_based_mc_2_noncompliant_product_log10,
    pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10=pr_ill_from_not_exclusion_list_and_level_based_mc_3_noncompliant_product_log10,
    # Tuenis
    tdr_equivalent_serotype=tdr$equivalent_serotype,
    tdr_sample_size=tdr$sample_size,
    tdr_sample_dose=tdr$dose,
    tdr_w1=tdr$w1,
    tdr_z1=tdr$z1,
    tdr_u1=tdr$u1,
    tdr_v1=tdr$v1,
    tdr_a=tdr$a,
    tdr_b=tdr$b,
    tdr_w2=tdr$w2,
    tdr_z2=tdr$z2,
    tdr_u2=tdr$u2,
    tdr_v2=tdr$v2,
    tdr_r=tdr$r,
    tdr_n=tdr$n,
    tdr_mean_infection_vector=tdr$mean_infection_vector,
    tdr_mean_conditional_illness=tdr$mean_conditional_illness,
    tdr_mean_pr_ill=tdr$mean_pr_ill
  )
  return(single_run)
  }
})