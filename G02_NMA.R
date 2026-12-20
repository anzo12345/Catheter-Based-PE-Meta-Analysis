# Bayesian network meta-analysis ------------------------------------------

library(dplyr)
library(tidyr)
library(purrr)
library(brms)
library(posterior)

dat <- readRDS("output/analysis_data.rds")

seed <- 20260824
control <- list(adapt_delta = 0.99, max_treedepth = 15)


# Shared functions --------------------------------------------------------

# Short treatment names used in the models.
treatment_code <- function(x) {
  recode(
    x,
    "Anticoagulation" = "AK",
    "USAT" = "USAT",
    "CDT" = "CDT",
    "Mechanical thrombectomy" = "MT",
    "Combined catheter therapy" = "Combined",
    .default = NA_character_
  )
}

treatment_label <- function(x) {
  recode(
    x,
    "AK" = "Anticoagulation",
    "USAT" = "USAT",
    "CDT" = "CDT",
    "MT" = "Mechanical thrombectomy",
    "Combined" = "Combined catheter therapy"
  )
}

# Anticoagulation is the reference treatment in the main network.
treatment_levels <- c("AK", "USAT", "CDT", "MT", "Combined")

# Posterior median and central 95% credible interval.
q3 <- function(x) unname(quantile(x, c(0.025, 0.5, 0.975)))




# Direct and indirect evidence for node splitting --------------------------

# Identify trials comparing both treatments of interest.
direct_trials <- function(data, treatment_a, treatment_b) {
  data |>
    distinct(trial_id, treatment) |>
    filter(treatment %in% c(treatment_a, treatment_b)) |>
    count(trial_id) |>
    # Both treatments must be present in the same trial.
    filter(n == 2) |>
    pull(trial_id)
}


# For multi-arm trials, retain only the two treatments being compared.
direct_data <- function(data, treatment_a, treatment_b) {
  studies <- direct_trials(data, treatment_a, treatment_b)
  
  data |>
    filter(
      trial_id %in% studies,
      treatment %in% c(treatment_a, treatment_b)
    ) |>
    droplevels() |>
    mutate(
      treatment = relevel(treatment, treatment_a),
      study_arm = interaction(trial_id, treatment, drop = TRUE)
    )
}


# Exclude entire trials providing direct evidence to avoid overlap
# between the direct and indirect analyses.
indirect_data <- function(data, treatment_a, treatment_b) {
  studies <- direct_trials(data, treatment_a, treatment_b)
  
  data |>
    filter(!trial_id %in% studies) |>
    droplevels() |>
    mutate(study_arm = interaction(trial_id, treatment, drop = TRUE))
}



# Shared functions: binary outcomes ---------------------------------------

# Convert comparison-level data to arm-level data.
# Each treatment arm within a trial should appear only once.
binary_data <- function(data) {
  
  # Exclude the systemic alteplase arm of STRATIFY.
  data <- data |>
    filter(intervention != "Systemic thrombolysis")
  
  # Extract event counts and sample sizes from the intervention arms.
  # Exclude arms with missing event counts or sample sizes.
  intervention <- data |>
    filter(!is.na(intervention_events), !is.na(intervention_total)) |>
    transmute(
      trial_id,
      treatment = treatment_code(intervention),
      events = intervention_events,
      total = intervention_total
    )
  
  # Extract the same information from the comparator arms.
  comparator <- data |>
    filter(!is.na(comparator_events), !is.na(comparator_total)) |>
    transmute(
      trial_id,
      treatment = treatment_code(comparator),
      events = comparator_events,
      total = comparator_total
    )
  
  # Combine intervention and comparator arms into one dataset.
  # In multi-arm trials such as PRETHA, the shared comparator arm
  # contributes only once, while both intervention arms are retained.
  bind_rows(intervention, comparator) |>
    filter(!is.na(treatment)) |>
    distinct() |>
    mutate(
      trial_id = factor(trial_id),
      
      # Set anticoagulation as the reference treatment.
      treatment = factor(treatment, levels = treatment_levels),
      
      # Create a unique identifier for each treatment arm within a trial.
      # This is used to model heterogeneity at the study-arm level.
      study_arm = interaction(trial_id, treatment, drop = TRUE)
    ) |>
    select(events, total, trial_id, treatment, study_arm) |>
    droplevels()
}




# Fit Bayesian binary NMA -------------------------------------------------

fit_binary_nma <- function(data, file, random = TRUE) {
  
  # For direct comparisons based on a single trial, fit a binomial
  # model without random effects, as between-study heterogeneity
  # cannot be estimated from one trial.
  if (nlevels(data$trial_id) == 1) {
    
    return(
      brm(
        events | trials(total) ~ treatment,
        data = data,
        family = binomial(link = "logit"),
        prior = c(
          prior(normal(-3, 1.5), class = "Intercept"),
          prior(normal(0, 0.5), class = "b")
        ),
        chains = 4,
        iter = 6000,
        warmup = 3000,
        cores = 4,
        seed = seed,
        init = function() list(Intercept = -3.5, b = array(0, 1)),
        control = control,
        file = file,
        file_refit = "on_change"
      )
    )
  }
  
  # Network models with two or more trials.
  # Identify baseline and treatment coefficients in the model matrix.
  x <- colnames(model.matrix(~ 0 + trial_id + treatment, data))
  treatment_terms <- x[grepl("^treatment", x)]
  
  # Trial-specific baseline risks on the logit scale.
  priors <- prior(normal(-3, 1.5), class = "b")
  
  # Apply a neutral treatment-effect prior to each treatment coefficient.
  # Normal(0, 0.5) on the log-OR scale, centred at OR = 1.
  for (term in treatment_terms) {
    priors <- c(
      priors,
      set_prior("normal(0, 0.5)", class = "b", coef = term)
    )
  }
  
  # Initial values: baseline risk ~3% and treatment OR = 1.
  b_init <- ifelse(grepl("^treatment", x), 0, -3.5)
  
  if (random) {
    
    # Turner-informed prior for between-study heterogeneity.
    # Random effects are specified at the study-arm level, so the
    # arm-level SD is tau / sqrt(2).
    priors <- c(
      priors,
      prior(
        lognormal(-2.085 - log(sqrt(2)), 0.775),
        class = "sd", group = "study_arm"
      )
    )
    
    init <- function() {
      list(
        b = b_init,
        sd_1 = array(0.1, 1),
        z_1 = matrix(0, 1, nlevels(data$study_arm))
      )
    }
    
    # Trial-specific baselines and study-arm random effects.
    form <- events | trials(total) ~
      0 + trial_id + treatment + (1 | study_arm)
    
  } else {
    
    # Fixed-effect model:
    # Allow baseline risks to differ between trials, but assume
    # the same relative treatment effect across trials.
    # No between-study heterogeneity is estimated.
    init <- function() list(b = b_init)
    
    form <- events | trials(total) ~
      0 + trial_id + treatment
  }
  
  brm(
    form,
    data = data,
    family = binomial(link = "logit"),
    prior = priors,
    chains = 4,
    iter = 6000,
    warmup = 3000,
    cores = 4,
    seed = seed,
    init = init,
    control = control,
    file = file,
    file_refit = "on_change"
  )
}




# Posterior risk ratios ---------------------------------------------------

binary_draws <- function(fit) {
  
  trial_levels <- levels(fit$data$trial_id)
  tx_levels <- levels(fit$data$treatment)
  
  # Predict event risks for every treatment within each included trial.
  newdata <- expand_grid(
    trial_id = trial_levels,
    treatment = tx_levels
  ) |>
    mutate(
      trial_id = factor(trial_id, levels = trial_levels),
      treatment = factor(treatment, levels = tx_levels),
      total = 1L
    )
  
  # Use the overall treatment effects without study-arm random effects.
  predictions <- posterior_epred(
    fit,
    newdata = newdata,
    re_formula = NA
  )
  
  # Average the predicted event risks equally across trials.
  control_risk <- rowMeans(
    predictions[, newdata$treatment == "AK", drop = FALSE]
  )
  
  # Anticoagulation is the reference treatment and therefore has RR = 1.
  out <- tibble(Anticoagulation = rep(1, nrow(predictions)))
  
  # Calculate posterior RRs for each treatment versus anticoagulation.
  for (tx in tx_levels[tx_levels != "AK"]) {
    
    treatment_risk <- rowMeans(
      predictions[, newdata$treatment == tx, drop = FALSE]
    )
    
    out[[treatment_label(tx)]] <- treatment_risk / control_risk
  }
  
  out
}



# Summarise posterior RRs and 95% credible intervals.
# RR < 1 indicates a lower event risk than with anticoagulation.
summarise_binary <- function(draws) {
  
  map_dfr(
    names(draws)[names(draws) != "Anticoagulation"],
    function(tx) {
      
      s <- q3(draws[[tx]])
      
      tibble(
        treatment = tx,
        comparator = "Anticoagulation",
        lower = s[1],
        rr = s[2],
        upper = s[3],
        probability_better = mean(draws[[tx]] < 1)
      )
    }
  )
}


# Summarise between-study heterogeneity.
tau_summary <- function(fit) {
  
  draws <- as_draws_df(fit)
  
  # Heterogeneity is not estimated in fixed-effect models.
  if (!"sd_study_arm__Intercept" %in% names(draws)) {
    return(tibble(
      lower = NA_real_,
      tau = NA_real_,
      upper = NA_real_
    ))
  }
  
  # Convert arm-level SD back to treatment-comparison heterogeneity.
  tau_quantiles <- q3(sqrt(2) * draws$sd_study_arm__Intercept)
  
  tibble(
    lower = tau_quantiles[1],
    tau = tau_quantiles[2],
    upper = tau_quantiles[3]
  )
}

# Posterior comparisons between all treatments.
league_binary <- function(draws) {
  
  tx <- names(draws)
  
  expand_grid(treatment = tx, comparator = tx) |>
    filter(treatment != comparator) |>
    mutate(
      # Calculate RR between two treatments from the same posterior draw.
      posterior = map2(
        treatment, comparator,
        ~ draws[[.x]] / draws[[.y]]
      ),
      lower = map_dbl(posterior, ~ q3(.x)[1]),
      rr = map_dbl(posterior, ~ q3(.x)[2]),
      upper = map_dbl(posterior, ~ q3(.x)[3]),
      probability_better = map_dbl(posterior, ~ mean(.x < 1))
    ) |>
    select(-posterior)
}





# Node splitting: binary outcomes -----------------------------------------

node_split_binary <- function(direct_fit, indirect_fit,
                              treatment_a, treatment_b) {
  
  # Calculate posterior event risks for a given treatment.
  get_risk <- function(fit, treatment) {
    
    draws <- as_draws_df(fit)
    treatment_coef <- paste0("b_treatment", treatment)
    
    # The reference treatment has no treatment coefficient,
    # corresponding to a log-OR of zero.
    treatment_effect <- if (treatment_coef %in% names(draws)) {
      draws[[treatment_coef]]
    } else {
      rep(0, nrow(draws))
    }
    
    if ("b_Intercept" %in% names(draws)) {
      
      # Direct model based on one trial with a single baseline risk.
      risk <- plogis(draws$b_Intercept + treatment_effect)
      
    } else {
      
      # Models with trial-specific baseline risks.
      # Calculate event risks within each trial and average across trials.
      baseline_coefs <- grep("^b_trial_id", names(draws), value = TRUE)
      
      risk <- rowMeans(
        sapply(baseline_coefs, function(x) {
          plogis(draws[[x]] + treatment_effect)
        })
      )
    }
    
    risk
  }
  
  # Calculate posterior RRs separately for the direct and indirect evidence.
  direct_rr <- get_risk(direct_fit, treatment_a) /
    get_risk(direct_fit, treatment_b)
  
  indirect_rr <- get_risk(indirect_fit, treatment_a) /
    get_risk(indirect_fit, treatment_b)
  
  # Randomly pair posterior draws from the two independent models.
  set.seed(seed)
  indirect_rr <- sample(
    indirect_rr,
    size = length(direct_rr),
    replace = length(indirect_rr) < length(direct_rr)
  )
  
  # Compare direct and indirect effects on the log-RR scale.
  # An inconsistency factor of zero indicates agreement.
  inconsistency <- log(direct_rr) - log(indirect_rr)
  
  s_if <- q3(inconsistency)
  s_ratio <- q3(exp(inconsistency))
  
  tibble(
    comparison = paste(
      treatment_label(treatment_a), "vs", treatment_label(treatment_b)
    ),
    direct = median(direct_rr),
    indirect = median(indirect_rr),
    inconsistency_factor = s_if[2],
    lower = s_if[1],
    upper = s_if[3],
    ratio_direct_to_indirect = s_ratio[2],
    ratio_lower = s_ratio[1],
    ratio_upper = s_ratio[3],
    
    # Two-sided posterior tail probability for inconsistency.
    node_split_p = 2 * min(
      mean(inconsistency > 0),
      mean(inconsistency < 0)
    )
  )
}






# All-cause mortality -----------------------------------------------------

mortality_data <- binary_data(dat$mortality)

print(mortality_data, n = Inf, width = Inf)

# Bayesian random-effects NMA
mortality_fit <- fit_binary_nma(
  mortality_data,
  "output/mortality_nma_random_effects"
)

# Fixed-effect sensitivity analysis
mortality_fixed_fit <- fit_binary_nma(
  mortality_data,
  "output/mortality_nma_fixed_effect",
  random = FALSE
)


# Posterior results
mortality_draws <- binary_draws(mortality_fit)
mortality_results <- summarise_binary(mortality_draws)

mortality_fixed_draws <- binary_draws(mortality_fixed_fit)
mortality_fixed_results <- summarise_binary(mortality_fixed_draws)

mortality_tau <- tau_summary(mortality_fit)
mortality_league <- league_binary(mortality_draws)

summary(mortality_fit)
print(mortality_results, n = Inf, width = Inf)
print(mortality_tau)
print(mortality_fixed_results, n = Inf, width = Inf)


# Node splitting ----------------------------------------------------------

# CDT versus mechanical thrombectomy.
# Fit separate models for the direct and indirect evidence.
mortality_direct_fit <- fit_binary_nma(
  direct_data(mortality_data, "CDT", "MT"),
  "output/mortality_direct_cdt_vs_mt",
  random = FALSE
)

mortality_indirect_fit <- fit_binary_nma(
  indirect_data(mortality_data, "CDT", "MT"),
  "output/mortality_indirect_cdt_vs_mt"
)


# USAT versus CDT.
mortality_direct_usat_cdt_fit <- fit_binary_nma(
  direct_data(mortality_data, "USAT", "CDT"),
  "output/mortality_direct_usat_vs_cdt",
  random = FALSE
)

mortality_indirect_usat_cdt_fit <- fit_binary_nma(
  indirect_data(mortality_data, "USAT", "CDT"),
  "output/mortality_indirect_usat_vs_cdt"
)


# Compare posterior estimates from the direct and indirect models.
mortality_consistency <- bind_rows(
  node_split_binary(
    mortality_direct_fit, mortality_indirect_fit, "CDT", "MT"
  ),
  node_split_binary(
    mortality_direct_usat_cdt_fit, mortality_indirect_usat_cdt_fit,
    "USAT", "CDT"
  )
)

print(mortality_consistency, n = Inf, width = Inf)






# Clinical deterioration or escalation to rescue therapy ------------------

# ICU admission did not contribute events to the pooled analysis.
clinical_data <- binary_data(dat$clinical_deterioration)

print(clinical_data, n = Inf, width = Inf)

# Bayesian random-effects NMA
clinical_fit <- fit_binary_nma(
  clinical_data,
  "output/clinical_deterioration_nma_random_effects"
)

# Fixed-effect sensitivity analysis
clinical_fixed_fit <- fit_binary_nma(
  clinical_data,
  "output/clinical_deterioration_nma_fixed_effect",
  random = FALSE
)


# Posterior results
clinical_draws <- binary_draws(clinical_fit)
clinical_results <- summarise_binary(clinical_draws)

clinical_fixed_draws <- binary_draws(clinical_fixed_fit)
clinical_fixed_results <- summarise_binary(clinical_fixed_draws)

clinical_tau <- tau_summary(clinical_fit)
clinical_league <- league_binary(clinical_draws)

summary(clinical_fit)
print(clinical_results, n = Inf, width = Inf)
print(clinical_tau)
print(clinical_fixed_results, n = Inf, width = Inf)


# Node splitting ----------------------------------------------------------

# CDT versus mechanical thrombectomy.
clinical_direct_fit <- fit_binary_nma(
  direct_data(clinical_data, "CDT", "MT"),
  "output/clinical_direct_cdt_vs_mt",
  random = FALSE
)

clinical_indirect_fit <- fit_binary_nma(
  indirect_data(clinical_data, "CDT", "MT"),
  "output/clinical_indirect_cdt_vs_mt"
)


# USAT versus CDT.
clinical_direct_usat_cdt_fit <- fit_binary_nma(
  direct_data(clinical_data, "USAT", "CDT"),
  "output/clinical_direct_usat_vs_cdt",
  random = FALSE
)

clinical_indirect_usat_cdt_fit <- fit_binary_nma(
  indirect_data(clinical_data, "USAT", "CDT"),
  "output/clinical_indirect_usat_vs_cdt"
)


# Compare posterior estimates from the direct and indirect models.
clinical_consistency <- bind_rows(
  node_split_binary(
    clinical_direct_fit, clinical_indirect_fit, "CDT", "MT"
  ),
  node_split_binary(
    clinical_direct_usat_cdt_fit, clinical_indirect_usat_cdt_fit,
    "USAT", "CDT"
  )
)

print(clinical_consistency, n = Inf, width = Inf)





# ISTH major bleeding within 7 days ---------------------------------------

bleeding_data <- dat$major_bleeding_isth |>
  filter(!is.na(follow_up_days), follow_up_days <= 7) |>
  binary_data()

print(bleeding_data, n = Inf, width = Inf)

# Bayesian random-effects NMA
bleeding_fit <- fit_binary_nma(
  bleeding_data,
  "output/major_bleeding_nma_random_effects"
)

# Fixed-effect sensitivity analysis
bleeding_fixed_fit <- fit_binary_nma(
  bleeding_data,
  "output/major_bleeding_nma_fixed_effect",
  random = FALSE
)


# Posterior results
bleeding_draws <- binary_draws(bleeding_fit)
bleeding_results <- summarise_binary(bleeding_draws)

bleeding_fixed_draws <- binary_draws(bleeding_fixed_fit)
bleeding_fixed_results <- summarise_binary(bleeding_fixed_draws)

bleeding_tau <- tau_summary(bleeding_fit)
bleeding_league <- league_binary(bleeding_draws)

summary(bleeding_fit)
print(bleeding_results, n = Inf, width = Inf)
print(bleeding_tau)
print(bleeding_fixed_results, n = Inf, width = Inf)

# No independent direct and indirect evidence available for node splitting.













# Shared functions: continuous outcomes -----------------------------------

# Convert comparison-level data to arm-level data.
# The outcome is specified by its mean, SD and sample size in each arm.
continuous_data <- function(data,
                            int_mean, int_sd, int_n,
                            con_mean, con_sd, con_n) {
  
  intervention <- data |>
    transmute(
      trial_id,
      treatment = treatment_code(intervention),
      value = {{ int_mean }},
      sd = {{ int_sd }},
      n = {{ int_n }}
    )
  
  comparator <- data |>
    transmute(
      trial_id,
      treatment = treatment_code(comparator),
      value = {{ con_mean }},
      sd = {{ con_sd }},
      n = {{ con_n }}
    )
  
  # Exclude arms with missing summary data and retain shared
  # comparator arms only once.
  bind_rows(intervention, comparator) |>
    filter(
      !is.na(treatment),
      !is.na(value),
      !is.na(sd),
      !is.na(n)
    ) |>
    distinct() |>
    mutate(
      se = sd / sqrt(n),
      trial_id = factor(trial_id),
      treatment = factor(treatment, levels = treatment_levels),
      study_arm = interaction(trial_id, treatment, drop = TRUE)
    ) |>
    droplevels()
}



# Fit Bayesian continuous NMA ---------------------------------------------

fit_continuous_nma <- function(data, response, file,
                               baseline_mean, baseline_sd,
                               effect_sd, tau_sd, random = TRUE) {
  
  # Priors are specified separately for each outcome on its original scale.
  baseline_prior <- paste0("normal(", baseline_mean, ", ", baseline_sd, ")")
  effect_prior <- paste0("normal(0, ", effect_sd, ")")
  
  # Single-trial direct comparison without between-study heterogeneity.
  if (nlevels(data$trial_id) == 1) {
    
    priors <- c(
      set_prior(baseline_prior, class = "Intercept"),
      set_prior(effect_prior, class = "b")
    )
    
    rhs <- "treatment"
    
  } else {
    
    # Identify trial-specific baseline and treatment coefficients.
    x <- colnames(model.matrix(~ 0 + trial_id + treatment, data))
    treatment_terms <- x[grepl("^treatment", x)]
    
    priors <- set_prior(baseline_prior, class = "b")
    
    # Centre each treatment effect at no difference.
    for (term in treatment_terms) {
      priors <- c(
        priors,
        set_prior(effect_prior, class = "b", coef = term)
      )
    }
    
    if (random) {
      
      # Scale heterogeneity to the study-arm level, as in the binary NMA.
      priors <- c(
        priors,
        set_prior(
          paste0("normal(0, ", tau_sd, " / sqrt(2))"),
          class = "sd", group = "study_arm"
        )
      )
      
      rhs <- "0 + trial_id + treatment + (1 | study_arm)"
      
    } else {
      
      # Fixed-effect model with trial-specific baselines.
      rhs <- "0 + trial_id + treatment"
    }
  }
  
  # Use a Gaussian likelihood for arm-level means with known SEs.
  form <- bf(
    as.formula(paste0(response, " | se(se, sigma = FALSE) ~ ", rhs))
  )
  
  brm(
    form,
    data = data,
    family = gaussian(),
    prior = priors,
    chains = 4,
    iter = 6000,
    warmup = 3000,
    cores = 4,
    seed = seed,
    control = control,
    file = file,
    file_refit = "on_change"
  )
}



# Posterior mean differences ----------------------------------------------

continuous_draws <- function(fit) {
  
  draws <- as_draws_df(fit)
  coefs <- grep("^b_treatment", names(draws), value = TRUE)
  
  # Anticoagulation is the reference treatment and therefore has MD = 0.
  out <- tibble(Anticoagulation = rep(0, nrow(draws)))
  
  # Treatment coefficients represent mean differences versus anticoagulation.
  for (coef in coefs) {
    tx <- sub("^b_treatment", "", coef)
    out[[treatment_label(tx)]] <- draws[[coef]]
  }
  
  out
}


# Summarise posterior MDs and 95% credible intervals.
# The direction of benefit depends on the outcome.
summarise_continuous <- function(draws, higher_better) {
  
  map_dfr(
    names(draws)[names(draws) != "Anticoagulation"],
    function(tx) {
      
      s <- q3(draws[[tx]])
      
      tibble(
        treatment = tx,
        comparator = "Anticoagulation",
        lower = s[1],
        md = s[2],
        upper = s[3],
        probability_better = if (higher_better) {
          mean(draws[[tx]] > 0)
        } else {
          mean(draws[[tx]] < 0)
        }
      )
    }
  )
}

# Posterior comparisons between all treatments.
league_continuous <- function(draws, higher_better) {
  
  tx <- names(draws)
  
  expand_grid(treatment = tx, comparator = tx) |>
    filter(treatment != comparator) |>
    mutate(
      # Calculate the difference between treatments within each posterior draw.
      posterior = map2(
        treatment, comparator,
        ~ draws[[.x]] - draws[[.y]]
      ),
      lower = map_dbl(posterior, ~ q3(.x)[1]),
      md = map_dbl(posterior, ~ q3(.x)[2]),
      upper = map_dbl(posterior, ~ q3(.x)[3]),
      probability_better = map_dbl(
        posterior,
        ~ if (higher_better) mean(.x > 0) else mean(.x < 0)
      )
    ) |>
    select(-posterior)
}




# Node splitting: continuous outcomes -------------------------------------

node_split_continuous <- function(direct_fit, indirect_fit,
                                  treatment_a, treatment_b) {
  
  # Extract the posterior treatment effect.
  # The reference treatment has a treatment effect of zero.
  get_effect <- function(fit, treatment) {
    
    draws <- as_draws_df(fit)
    coef <- paste0("b_treatment", treatment)
    
    if (coef %in% names(draws)) {
      draws[[coef]]
    } else {
      rep(0, nrow(draws))
    }
  }
  
  # Calculate direct and indirect mean differences separately.
  direct_md <- get_effect(direct_fit, treatment_a) -
    get_effect(direct_fit, treatment_b)
  
  indirect_md <- get_effect(indirect_fit, treatment_a) -
    get_effect(indirect_fit, treatment_b)
  
  # Randomly pair posterior draws from the two independent models.
  set.seed(seed)
  indirect_md <- sample(
    indirect_md,
    size = length(direct_md),
    replace = length(indirect_md) < length(direct_md)
  )
  
  # An inconsistency factor of zero indicates agreement.
  inconsistency <- direct_md - indirect_md
  s <- q3(inconsistency)
  
  tibble(
    comparison = paste(
      treatment_label(treatment_a), "vs", treatment_label(treatment_b)
    ),
    direct = median(direct_md),
    indirect = median(indirect_md),
    inconsistency_factor = s[2],
    lower = s[1],
    upper = s[3],
    node_split_p = 2 * min(
      mean(inconsistency > 0),
      mean(inconsistency < 0)
    )
  )
}




# Length of stay ----------------------------------------------------------

# Estimate means and SDs from medians and IQRs using Luo and Wan methods.
mean_luo <- function(median, q1, q3, n) {
  (0.7 + 0.39 / n) * median + (0.15 - 0.19 / n) * (q1 + q3)
}

sd_wan <- function(q1, q3, n) {
  (q3 - q1) / (2 * qnorm((0.75 * n - 0.125) / (n + 0.25)))
}


# Include both reported means/SDs and converted median/IQR data.
los <- dat$length_of_stay |>
  filter(
    intervention != "Systemic thrombolysis",
    !is.na(measure)
  ) |>
  mutate(
    int_mean = if_else(
      measure == "mean_sd", intervention_value,
      mean_luo(intervention_value, intervention_low, intervention_high, intervention_n)
    ),
    int_sd = if_else(
      measure == "mean_sd", intervention_low,
      sd_wan(intervention_low, intervention_high, intervention_n)
    ),
    con_mean = if_else(
      measure == "mean_sd", comparator_value,
      mean_luo(comparator_value, comparator_low, comparator_high, comparator_n)
    ),
    con_sd = if_else(
      measure == "mean_sd", comparator_low,
      sd_wan(comparator_low, comparator_high, comparator_n)
    )
  )

los_data <- continuous_data(
  los,
  int_mean, int_sd, intervention_n,
  con_mean, con_sd, comparator_n
) |>
  transmute(mean = value, se, trial_id, treatment, study_arm) |>
  droplevels()

print(los_data, n = Inf, width = Inf)


# Priors specified in days.
# Trial-specific baseline means are centred at 7 days.
# The Normal(0, 3) prior is centred at no treatment effect.
# A half-Normal(0, 2) prior is used for tau.
fit_los_nma <- function(data, file, random = TRUE) {
  fit_continuous_nma(
    data,
    response = "mean",
    file = file,
    baseline_mean = 7,
    baseline_sd = 5,
    effect_sd = 3,
    tau_sd = 2,
    random = random
  )
}


# Bayesian random-effects NMA
los_fit <- fit_los_nma(los_data, "output/los_nma_random_effects")

# Fixed-effect sensitivity analysis
los_fixed_fit <- fit_los_nma(
  los_data,
  "output/los_nma_fixed_effect",
  random = FALSE
)


# Posterior results: negative values indicate shorter hospital stay.
los_draws <- continuous_draws(los_fit)
los_results <- summarise_continuous(los_draws, higher_better = FALSE)

los_fixed_draws <- continuous_draws(los_fixed_fit)
los_fixed_results <- summarise_continuous(
  los_fixed_draws, higher_better = FALSE
)

los_tau <- tau_summary(los_fit)
los_league <- league_continuous(los_draws, higher_better = FALSE)

summary(los_fit)
print(los_results, n = Inf, width = Inf)
print(los_tau)
print(los_fixed_results, n = Inf, width = Inf)


# Node splitting ----------------------------------------------------------

# CDT versus mechanical thrombectomy.
los_direct_fit <- fit_los_nma(
  direct_data(los_data, "CDT", "MT"),
  "output/los_direct_cdt_vs_mt",
  random = FALSE
)

los_indirect_fit <- fit_los_nma(
  indirect_data(los_data, "CDT", "MT"),
  "output/los_indirect_cdt_vs_mt"
)


# USAT versus CDT.
los_direct_usat_cdt_fit <- fit_los_nma(
  direct_data(los_data, "USAT", "CDT"),
  "output/los_direct_usat_vs_cdt",
  random = FALSE
)

los_indirect_usat_cdt_fit <- fit_los_nma(
  indirect_data(los_data, "USAT", "CDT"),
  "output/los_indirect_usat_vs_cdt"
)


los_consistency <- bind_rows(
  node_split_continuous(
    los_direct_fit, los_indirect_fit, "CDT", "MT"
  ),
  node_split_continuous(
    los_direct_usat_cdt_fit, los_indirect_usat_cdt_fit, "USAT", "CDT"
  )
)

print(los_consistency, n = Inf, width = Inf)




# RV/LV ratio within 48 hours ---------------------------------------------

# Include absolute reductions in RV/LV ratio within 48 hours.
rvlv <- dat$rv_lv |>
  filter(
    intervention != "Systemic thrombolysis",
    scale == "absolute",
    follow_up_hours <= 48
  )

rvlv_data <- continuous_data(
  rvlv,
  intervention_change, intervention_sd, intervention_n,
  comparator_change, comparator_sd, comparator_n
) |>
  filter(treatment %in% c("AK", "USAT", "CDT", "MT")) |>
  transmute(change = value, se, trial_id, treatment, study_arm) |>
  droplevels()

print(rvlv_data, n = Inf, width = Inf)


# Priors specified on the RV/LV ratio scale.
# Trial-specific baseline reductions are centred at 0.2.
# The Normal(0, 0.3) prior is centred at no treatment effect.
# A half-Normal(0, 0.1) prior is used for tau.
fit_rvlv_nma <- function(data, file, random = TRUE) {
  fit_continuous_nma(
    data,
    response = "change",
    file = file,
    baseline_mean = 0.2,
    baseline_sd = 0.3,
    effect_sd = 0.3,
    tau_sd = 0.1,
    random = random
  )
}


# Bayesian random-effects NMA
rvlv_fit <- fit_rvlv_nma(rvlv_data, "output/rvlv_nma_random_effects")

# Fixed-effect sensitivity analysis
rvlv_fixed_fit <- fit_rvlv_nma(
  rvlv_data,
  "output/rvlv_nma_fixed_effect",
  random = FALSE
)


# Positive values indicate greater RV/LV ratio reduction.
rvlv_draws <- continuous_draws(rvlv_fit)
rvlv_results <- summarise_continuous(rvlv_draws, higher_better = TRUE)

rvlv_fixed_draws <- continuous_draws(rvlv_fixed_fit)
rvlv_fixed_results <- summarise_continuous(
  rvlv_fixed_draws, higher_better = TRUE
)

rvlv_tau <- tau_summary(rvlv_fit)
rvlv_league <- league_continuous(rvlv_draws, higher_better = TRUE)

summary(rvlv_fit)
print(rvlv_results, n = Inf, width = Inf)
print(rvlv_tau)
print(rvlv_fixed_results, n = Inf, width = Inf)


# Node splitting ----------------------------------------------------------

# USAT versus CDT.
rvlv_direct_usat_cdt_fit <- fit_rvlv_nma(
  direct_data(rvlv_data, "USAT", "CDT"),
  "output/rvlv_direct_usat_vs_cdt",
  random = FALSE
)

rvlv_indirect_usat_cdt_fit <- fit_rvlv_nma(
  indirect_data(rvlv_data, "USAT", "CDT"),
  "output/rvlv_indirect_usat_vs_cdt"
)

rvlv_consistency <- node_split_continuous(
  rvlv_direct_usat_cdt_fit, rvlv_indirect_usat_cdt_fit, "USAT", "CDT"
)

print(rvlv_consistency, n = Inf, width = Inf)





# Refined Miller score within 48-96 hours ----------------------------------

# Include trials reporting reduction in refined modified Miller score
# with complete arm-level summary data.
miller <- dat$miller_score |>
  filter(
    intervention != "Systemic thrombolysis",
    scale == "RMMS",
    between(follow_up_hours, 48, 96),
    !is.na(intervention_change),
    !is.na(intervention_sd),
    !is.na(intervention_n),
    !is.na(comparator_change),
    !is.na(comparator_sd),
    !is.na(comparator_n)
  )

miller_data <- continuous_data(
  miller,
  intervention_change, intervention_sd, intervention_n,
  comparator_change, comparator_sd, comparator_n
) |>
  transmute(change = value, se, trial_id, treatment, study_arm) |>
  droplevels()

print(miller_data, n = Inf, width = Inf)


# Priors specified on the refined Miller score scale.
# Trial-specific baseline changes are centred at zero.
# The Normal(0, 5) prior is centred at no treatment effect.
# A half-Normal(0, 2) prior is used for tau.
fit_miller_nma <- function(data, file, random = TRUE) {
  fit_continuous_nma(
    data,
    response = "change",
    file = file,
    baseline_mean = 0,
    baseline_sd = 5,
    effect_sd = 5,
    tau_sd = 2,
    random = random
  )
}


# Bayesian random-effects NMA
miller_fit <- fit_miller_nma(miller_data, "output/miller_nma_random_effects")

# Fixed-effect sensitivity analysis
miller_fixed_fit <- fit_miller_nma(
  miller_data,
  "output/miller_nma_fixed_effect",
  random = FALSE
)


# Positive values indicate greater reduction in thrombus burden.
miller_draws <- continuous_draws(miller_fit)
miller_results <- summarise_continuous(miller_draws, higher_better = TRUE)

miller_fixed_draws <- continuous_draws(miller_fixed_fit)
miller_fixed_results <- summarise_continuous(
  miller_fixed_draws, higher_better = TRUE
)

miller_tau <- tau_summary(miller_fit)
miller_league <- league_continuous(miller_draws, higher_better = TRUE)

summary(miller_fit)
print(miller_results, n = Inf, width = Inf)
print(miller_tau)
print(miller_fixed_results, n = Inf, width = Inf)

# No independent direct and indirect evidence available for node splitting.







# Systolic pulmonary artery pressure within 48 hours -----------------------

# Include follow-up sPAP measured by echocardiography.
spap <- dat$pulmonary_artery_pressure |>
  filter(
    pap_type == "sPAP",
    measurement_method == "Echocardiography",
    follow_up_hours <= 48
  )

spap_data <- continuous_data(
  spap,
  intervention_value, intervention_sd, intervention_n,
  comparator_value, comparator_sd, comparator_n
) |>
  transmute(mean = value, se, trial_id, treatment, study_arm) |>
  droplevels()

print(spap_data, n = Inf, width = Inf)


# Priors specified in mmHg.
# Trial-specific baseline means are centred at 45 mmHg.
# The Normal(0, 15) prior is centred at no treatment effect.
# A half-Normal(0, 5) prior is used for tau.
fit_spap_nma <- function(data, file, random = TRUE) {
  fit_continuous_nma(
    data,
    response = "mean",
    file = file,
    baseline_mean = 45,
    baseline_sd = 20,
    effect_sd = 15,
    tau_sd = 5,
    random = random
  )
}


# Bayesian random-effects NMA
spap_fit <- fit_spap_nma(spap_data, "output/spap_nma_random_effects")

# Fixed-effect sensitivity analysis
spap_fixed_fit <- fit_spap_nma(
  spap_data,
  "output/spap_nma_fixed_effect",
  random = FALSE
)


# Negative values indicate lower follow-up sPAP.
spap_draws <- continuous_draws(spap_fit)
spap_results <- summarise_continuous(spap_draws, higher_better = FALSE)

spap_fixed_draws <- continuous_draws(spap_fixed_fit)
spap_fixed_results <- summarise_continuous(
  spap_fixed_draws, higher_better = FALSE
)

spap_tau <- tau_summary(spap_fit)
spap_league <- league_continuous(spap_draws, higher_better = FALSE)

summary(spap_fit)
print(spap_results, n = Inf, width = Inf)
print(spap_tau)
print(spap_fixed_results, n = Inf, width = Inf)

# No independent direct and indirect evidence available for node splitting.




# Save results ------------------------------------------------------------

nma_output <- function(results, tau, draws, league, fixed_results,
                       consistency = NULL) {
  list(
    results = results,
    tau = tau,
    draws = draws,
    league = league,
    fixed_results = fixed_results,
    consistency = consistency
  )
}

nma_results <- list(
  mortality = nma_output(
    mortality_results, mortality_tau, mortality_draws,
    mortality_league, mortality_fixed_results, mortality_consistency
  ),
  
  clinical_deterioration = nma_output(
    clinical_results, clinical_tau, clinical_draws,
    clinical_league, clinical_fixed_results, clinical_consistency
  ),
  
  major_bleeding = nma_output(
    bleeding_results, bleeding_tau, bleeding_draws,
    bleeding_league, bleeding_fixed_results
  ),
  
  length_of_stay = nma_output(
    los_results, los_tau, los_draws,
    los_league, los_fixed_results, los_consistency
  ),
  
  rv_lv = nma_output(
    rvlv_results, rvlv_tau, rvlv_draws,
    rvlv_league, rvlv_fixed_results, rvlv_consistency
  ),
  
  refined_miller_score = nma_output(
    miller_results, miller_tau, miller_draws,
    miller_league, miller_fixed_results
  ),
  
  spap = nma_output(
    spap_results, spap_tau, spap_draws,
    spap_league, spap_fixed_results
  )
)

saveRDS(nma_results, "output/nma_results.rds")


