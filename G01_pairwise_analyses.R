# Analysis ----------------------------------------------------------------
library(dplyr)
library(tidyr)
library(stringr)
library(brms)
library(posterior)

dat <- readRDS("output/analysis_data.rds")
dir.create("output", showWarnings = FALSE)

catheter_treatments <- c(
  "USAT", "CDT", "Mechanical thrombectomy", "Combined catheter therapy"
)

seed <- 20260824
control <- list(adapt_delta = 0.99, max_treedepth = 15)


# Shared functions: binary outcomes --------------------------------------
clean_trial_id <- function(x) {
  if_else(str_detect(x, "^A Randomized Pilot Trial"), "Shahidi 2026", x)
}

prepare_binary <- function(data) {
  data |>
    mutate(trial_id = clean_trial_id(trial_id)) |>
    filter(
      intervention %in% catheter_treatments,
      comparator == "Anticoagulation",
      !is.na(intervention_events),
      !is.na(comparator_events)
    ) |>
    group_by(trial_id) |>
    summarise(
      catheter_events = sum(intervention_events),
      catheter_total = sum(intervention_total),
      anticoag_events = first(comparator_events),
      anticoag_total = first(comparator_total),
      .groups = "drop"
    )
}

#pivot to long format
binary_long <- function(data) {
  data |>
    pivot_longer(
      -trial_id,
      names_to = c("arm", ".value"),
      names_pattern = "(catheter|anticoag)_(events|total)"
    ) |>
    mutate(
      treatment = as.integer(arm == "catheter"),
      trial_id = factor(trial_id)
    )
}

#define priors
binary_priors <- c(
  prior(normal(-3, 1.5), class = "b"),   # Trial-specific baseline mortality risks.
  # The prior regularises baseline risks, which is useful because several
  # trials have few or no deaths.
  prior(normal(0, 0.5), class = "b", coef = "treatment"), 
  # The prior is neutral, centred at OR = 1.
  prior(
    lognormal(-2.085, 0.775), # Between-trial heterogeneity on the log scale.
    # This is the (sq) Turner-informed prior defined in the protocol. 
    class = "sd", group = "trial_id", coef = "treatment"
  )
)

# Initial values: baseline risk ~3%, OR = 1 and tau = 0.1
binary_init <- function(data) {
  x <- colnames(model.matrix(~ 0 + trial_id + treatment, data))
  b <- ifelse(x == "treatment", 0, -3.5)
  
  function() {
    list(
      b = unname(b),
      sd_1 = array(0.1, 1), #tau start
      z_1 = matrix(0, 1, nlevels(data$trial_id))
    )
  }
}


# Fit Bayesian random-effects model
# Logistic regression model -> OR -> then calculate RR and absolute 
fit_binary <- function(data, file) {
  brm(
    events | trials(total) ~
      0 + trial_id + treatment + (0 + treatment | trial_id),
    data = data,
    family = binomial(link = "logit"),
    prior = binary_priors,
    chains = 4,
    iter = 6000,
    warmup = 3000,
    cores = 4,
    seed = seed,
    init = binary_init(data),
    control = control,
    file = file,
    file_refit = "on_change"
  )
}


# Fit Bayesian fixed-effect model
# Used as a sensitivity analysis for binary outcomes.
fit_binary_fixed <- function(data, file) {
  brm(
    events | trials(total) ~ 1 + treatment,
    data = data,
    family = binomial(link = "logit"),
    prior = c(
      prior(normal(-3, 1.5), class = "Intercept"),
      prior(normal(0, 0.5), class = "b", coef = "treatment")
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
}

#diagnostics
diagnostics <- function(fit) {
  x <- nuts_params(fit)
  tibble(
    divergences = sum(x$Value[x$Parameter == "divergent__"]),
    maximum_treedepth = sum(
      x$Parameter == "treedepth__" & x$Value >= 15
    )
  )
}


# Summarise posterior draws
# Returns the median and central 95% credible interval.
q3 <- function(x) unname(quantile(x, c(0.025, 0.5, 0.975)))

summarise_binary <- function(fit, data, benefit = TRUE) {
  
  # Extract posterior draws and transform the treatment effect to OR. 
  draws <- as_draws_df(fit)
  or_draws <- exp(draws$b_treatment) #b-koeff for treatment
  
  # For fixed-effect models without a trial-specific random-effect term,
  # create predictions for control and catheter treatment.
  if (
    nlevels(data$trial_id) == 1 &&
    !"sd_trial_id__treatment" %in% names(draws)
  ) {
    
    newdata <- tibble(
      treatment = c(0, 1),
      total = 1L
    )
    
  } else {
    
    # For random-effects models, risks are predicted for both treatments
    # within each included trial.
    newdata <- expand_grid(
      trial_id = levels(data$trial_id),
      treatment = c(0, 1)
    ) |>
      mutate(
        trial_id = factor(
          trial_id,
          levels = levels(data$trial_id)
        ),
        total = 1L
      )
  }
  
  # Predict event probabilities using the overall treatment effect.
  predictions <- posterior_epred(
    fit,
    newdata = newdata,
    re_formula = NA
  )
  
  # Average the model-based risks across the included trials.
  control_risk_draws <- rowMeans(
    predictions[
      ,
      seq(1, ncol(predictions), by = 2),
      drop = FALSE
    ]
  )
  
  catheter_risk_draws <- rowMeans(
    predictions[
      ,
      seq(2, ncol(predictions), by = 2),
      drop = FALSE
    ]
  )
  
  # Calculate the absolute effect for each posterior draw.
  # For efficacy outcomes, positive values indicate risk reduction.
  # For bleeding outcomes, positive values indicate risk increase.
  absolute_effect_draws <- if (benefit) {
    control_risk_draws - catheter_risk_draws
  } else {
    catheter_risk_draws - control_risk_draws
  }
  
  # Risk ratio: catheter treatment versus anticoagulation
  rr_draws <- catheter_risk_draws / control_risk_draws
  
  # Summarise relative and absolute effects.
  or_summary <- q3(or_draws)
  rr_summary <- q3(rr_draws)
  control_summary <- 100 * q3(control_risk_draws)
  catheter_summary <- 100 * q3(catheter_risk_draws)
  absolute_summary <- 100 * q3(absolute_effect_draws)
  
  # Summarise between-trial heterogeneity when estimated.
  tau_summary <- if (
    "sd_trial_id__treatment" %in% names(draws)
  ) {
    q3(draws$sd_trial_id__treatment)
  } else {
    rep(NA_real_, 3)
  }
  
  # Posterior probability of benefit, or harm for bleeding outcomes.
  probability_benefit <- if (benefit) {
    mean(rr_draws < 1)
  } else {
    mean(rr_draws > 1)
  }
  
  # Posterior probabilities on the absolute risk scale with thresholds.
  # The 2-percentage-point threshold was prespecified.
  # Thresholds of 1 and 3 percentage points were added post hoc.
  probability_any_absolute_effect <-
    mean(absolute_effect_draws > 0)
  
  probability_absolute_effect_2pp <-
    mean(absolute_effect_draws >= 0.02)
  
  probability_opposite_effect_2pp <-
    mean(absolute_effect_draws <= -0.02)
  
  #Summarise results
  result <- tibble(
    included_trials =
      paste(levels(data$trial_id), collapse = "; "),
    
    trials =
      nlevels(data$trial_id),
    
    or_lower = or_summary[1],
    or = or_summary[2],
    or_upper = or_summary[3],
    
    rr_lower = rr_summary[1],
    rr = rr_summary[2],
    rr_upper = rr_summary[3],
    
    probability_benefit =
      probability_benefit,
    
    control_lower = control_summary[1],
    control_risk = control_summary[2],
    control_upper = control_summary[3],
    
    catheter_lower = catheter_summary[1],
    catheter_risk = catheter_summary[2],
    catheter_upper = catheter_summary[3],
    
    difference_lower = absolute_summary[1],
    difference = absolute_summary[2],
    difference_upper = absolute_summary[3],
    
    probability_any_absolute_effect =
      probability_any_absolute_effect,
    
    probability_absolute_effect_1pp =
      mean(absolute_effect_draws >= 0.01),
    
    probability_absolute_effect_2pp =
      probability_absolute_effect_2pp,
    
    probability_absolute_effect_3pp =
      mean(absolute_effect_draws >= 0.03),
    
    probability_opposite_effect_2pp =
      probability_opposite_effect_2pp,
    
    tau_lower = tau_summary[1],
    tau = tau_summary[2],
    tau_upper = tau_summary[3]
  )
  
  bind_cols(
    result,
    diagnostics(fit)
  )
}




# Mortality ---------------------------------------------------------------

# STRATIFY: IV alteplase arm excluded.
# PEERLESS: excluded as there is no anticoagulation comparator.
# PRETHA: catheter arms combined, shared anticoagulation arm counted once.

mortality_long <- dat$mortality |>
  prepare_binary() |>
  binary_long()

print(mortality_long, n = Inf, width = Inf)

# Bayesian random-effects model
mortality_fit <- fit_binary(
  mortality_long,
  "output/mortality_random_effects"
)

# Positive absolute effects indicate lower mortality with catheter treatment.
mortality_results <- summarise_binary(mortality_fit, mortality_long)

summary(mortality_fit)
print(mortality_results, n = Inf, width = Inf)



# Major bleeding ----------------------------------------------------------
# ISTH major bleeding within approximately 7 days.

major_bleeding_isth_7d_long <- dat$major_bleeding_isth |>
  filter(!is.na(follow_up_days), follow_up_days <= 7) |>
  prepare_binary() |>
  binary_long()

print(major_bleeding_isth_7d_long, n = Inf, width = Inf)

# Bayesian random-effects model
major_bleeding_isth_7d_fit <- fit_binary(
  major_bleeding_isth_7d_long,
  "output/major_bleeding_isth_7d"
)

# Positive absolute effects indicate increased bleeding risk.
major_bleeding_results <- summarise_binary(
  major_bleeding_isth_7d_fit,
  major_bleeding_isth_7d_long,
  benefit = FALSE
) |>
  mutate(analysis = "ISTH major bleeding within 7 days", .before = 1)

summary(major_bleeding_isth_7d_fit)
print(major_bleeding_results, n = Inf, width = Inf)




# Clinical deterioration or escalation to rescue therapy ------------------
# Trial-reported clinical deterioration or escalation to rescue therapy.

clinical_long <- dat$clinical_deterioration |>
  prepare_binary() |>
  binary_long()

print(clinical_long, n = Inf, width = Inf)

# Bayesian random-effects model
clinical_fit <- fit_binary(
  clinical_long,
  "output/clinical_deterioration_random_effects"
)

clinical_results <- summarise_binary(clinical_fit, clinical_long)

summary(clinical_fit)
print(clinical_results, n = Inf, width = Inf)





# Serious adverse events -------------------------------------------------
# Trial-reported serious adverse events.

sae_long <- dat$serious_adverse_events |>
  prepare_binary() |>
  binary_long()

print(sae_long, n = Inf, width = Inf)

# Bayesian random-effects model
sae_fit <- fit_binary(
  sae_long,
  "output/serious_adverse_events"
)

sae_results <- summarise_binary(sae_fit, sae_long)

summary(sae_fit)
print(sae_results, n = Inf, width = Inf)









# Shared functions: continuous outcomes -----------------------------------

# Combine means and SDs from multiple intervention arms.
combined_mean <- function(mean, n) {
  sum(n * mean) / sum(n)
}

combined_sd <- function(mean, sd, n) {
  m <- combined_mean(mean, n)
  sqrt(sum((n - 1) * sd^2 + n * (mean - m)^2) / (sum(n) - 1))
}


# Bayesian random-effects meta-analysis of mean differences (gaussian).
# Study-level mean differences are modelled using their known SEs.
# Priors are specified separately for each outcome.
fit_continuous <- function(data, priors, file) {
  brm(
    mean_difference | se(se, sigma = FALSE) ~ 1 + (1 | trial_id),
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


# Summarise posterior mean differences and heterogeneity.
summarise_continuous <- function(fit, higher_is_better = FALSE) {
  
  draws <- as_draws_df(fit)
  md_draws <- draws$b_Intercept
  tau_draws <- draws$sd_trial_id__Intercept
  
  md_summary <- q3(md_draws)
  tau_summary <- q3(tau_draws)
  
  probability_benefit <- if (higher_is_better) {
    mean(md_draws > 0)
  } else {
    mean(md_draws < 0)
  }
  
  result <- tibble(
    md_lower = md_summary[1],
    md = md_summary[2],
    md_upper = md_summary[3],
    
    probability_benefit = probability_benefit,
    
    tau_lower = tau_summary[1],
    tau = tau_summary[2],
    tau_upper = tau_summary[3]
  )
  
  bind_cols(result, diagnostics(fit))
}






# Length of stay ----------------------------------------------------------

# Estimate means and SDs from medians and IQRs using Luo and Wan methods.
mean_luo <- function(median, q1, q3, n) {
  (0.7 + 0.39 / n) * median + (0.15 - 0.19 / n) * (q1 + q3)
}

sd_wan <- function(q1, q3, n) {
  (q3 - q1) / (2 * qnorm((0.75 * n - 0.125) / (n + 0.25)))
}


# Prepare study-level mean differences.
los_converted <- dat$length_of_stay |>
  mutate(trial_id = clean_trial_id(trial_id)) |>
  filter(
    intervention %in% catheter_treatments,
    comparator == "Anticoagulation",
    !is.na(measure)
  ) |>
  mutate(
    arm_mean = if_else(
      measure == "mean_sd", intervention_value,
      mean_luo(intervention_value, intervention_low, intervention_high, intervention_n)
    ),
    arm_sd = if_else(
      measure == "mean_sd", intervention_low,
      sd_wan(intervention_low, intervention_high, intervention_n)
    ),
    anticoag_mean = if_else(
      measure == "mean_sd", comparator_value,
      mean_luo(comparator_value, comparator_low, comparator_high, comparator_n)
    ),
    anticoag_sd = if_else(
      measure == "mean_sd", comparator_low,
      sd_wan(comparator_low, comparator_high, comparator_n)
    )
  ) |>
  group_by(trial_id) |>
  summarise(
    # Combine catheter arms and include the shared comparator once.
    catheter_mean = combined_mean(arm_mean, intervention_n),
    catheter_sd = combined_sd(arm_mean, arm_sd, intervention_n),
    catheter_n = sum(intervention_n),
    anticoag_mean = first(anticoag_mean),
    anticoag_sd = first(anticoag_sd),
    anticoag_n = first(comparator_n),
    .groups = "drop"
  ) |>
  mutate(
    mean_difference = catheter_mean - anticoag_mean,
    se = sqrt(catheter_sd^2 / catheter_n + anticoag_sd^2 / anticoag_n),
    trial_id = factor(trial_id)
  )

print(los_converted, n = Inf, width = Inf)


# Priors are specified in days.
# The Normal(0, 3) prior is centred at no difference and allows
# for relatively large differences in hospital length of stay.
# No heterogeneity prior was prespecified for continuous outcomes.
# A half-Normal(0, 2) prior is used for tau, as heterogeneity
# cannot be negative.
los_priors <- c(
  prior(normal(0, 3), class = "Intercept"),
  prior(normal(0, 2), class = "sd", group = "trial_id", coef = "Intercept")
)

los_converted_fit <- fit_continuous(
  los_converted,
  priors = los_priors,
  file = "output/length_of_stay_converted_median_iqr"
)


# Negative mean differences indicate shorter hospital stay.
los_draws <- as_draws_df(los_converted_fit)$b_Intercept

los_results <- summarise_continuous(los_converted_fit) |>
  rename(probability_shorter = probability_benefit) |>
  mutate(
    analysis = "Including converted median and IQR",
    included_trials = paste(los_converted$trial_id, collapse = "; "),
    trials = nrow(los_converted),
    .before = 1
  ) |>
  mutate(
    probability_reduction_1_day = mean(los_draws <= -1),
    probability_increase_1_day = mean(los_draws >= 1),
    .after = probability_shorter
  )

summary(los_converted_fit)
print(los_results, n = Inf, width = Inf)






# RV/LV ratio within 48 hours ---------------------------------------------

# Include trials reporting absolute reduction in RV/LV ratio within 48 hours
# with sufficient data to calculate the SE.
rv_lv_data <- dat$rv_lv |>
  filter(
    trial_id %in% c(
      "ULTIMA 2014",
      "STORM-PE 2026",
      "HI-PEITHO 2026",
      "BETULA"
    ),
    scale == "absolute",
    follow_up_hours <= 48
  ) |>
  mutate(
    mean_difference = intervention_change - comparator_change,
    se = sqrt(intervention_sd^2 / intervention_n +
                comparator_sd^2 / comparator_n),
    trial_id = factor(trial_id)
  )

print(rv_lv_data, n = Inf, width = Inf)


# Priors are specified on the RV/LV ratio scale.
# The Normal(0, 0.3) prior is centred at no difference.
# A half-Normal(0, 0.1) prior is used for tau.
rv_lv_priors <- c(
  prior(normal(0, 0.3), class = "Intercept"),
  prior(normal(0, 0.1), class = "sd", group = "trial_id")
)

rv_lv_fit <- fit_continuous(
  rv_lv_data,
  priors = rv_lv_priors,
  file = "output/rv_lv_48h"
)

# Positive values indicate greater RV/LV ratio reduction.
rv_lv_results <- summarise_continuous(
  rv_lv_fit,
  higher_is_better = TRUE
) |>
  rename(probability_greater_reduction = probability_benefit)

summary(rv_lv_fit)
print(rv_lv_results, n = Inf, width = Inf)





# Refined Miller score ----------------------------------------------------

# Include trials reporting reduction in refined modified Miller score
# at 48–96 hours with sufficient data to calculate the SE.
miller_data <- dat$miller_score |>
  filter(
    intervention %in% catheter_treatments,
    comparator == "Anticoagulation",
    scale == "RMMS",
    between(follow_up_hours, 48, 96),
    !is.na(intervention_change),
    !is.na(comparator_change),
    !is.na(intervention_sd),
    !is.na(comparator_sd),
    !is.na(intervention_n),
    !is.na(comparator_n)
  ) |>
  mutate(
    mean_difference = intervention_change - comparator_change,
    se = sqrt(intervention_sd^2 / intervention_n +
                comparator_sd^2 / comparator_n),
    trial_id = factor(trial_id)
  )

print(miller_data, n = Inf, width = Inf)


# Priors are specified on the refined Miller score scale.
# The Normal(0, 5) prior is centred at no difference.
# A half-Normal(0, 2) prior is used for tau.
miller_priors <- c(
  prior(normal(0, 5), class = "Intercept"),
  prior(normal(0, 2), class = "sd", group = "trial_id")
)

miller_fit <- fit_continuous(
  miller_data,
  priors = miller_priors,
  file = "output/refined_miller_score"
)

# Positive values indicate greater reduction in thrombus burden.
miller_results <- summarise_continuous(
  miller_fit,
  higher_is_better = TRUE
) |>
  rename(probability_greater_reduction = probability_benefit)

summary(miller_fit)
print(miller_results, n = Inf, width = Inf)







# Systolic pulmonary artery pressure within 48 hours -----------------------

# Include follow-up sPAP measured by echocardiography.
spap_data <- dat$pulmonary_artery_pressure |>
  filter(
    intervention %in% catheter_treatments,
    comparator == "Anticoagulation",
    pap_type == "sPAP",
    measurement_method == "Echocardiography",
    follow_up_hours <= 48
  ) |>
  select(
    trial_id, study_id, intervention, comparator,
    intervention_value, intervention_sd, intervention_n,
    comparator_value, comparator_sd, comparator_n,
    follow_up_hours
  )


# Combine the two PRETHA catheter arms and include the shared
# anticoagulation arm only once.
pretha_spap <- spap_data |>
  filter(str_detect(study_id, "^PRETHA"))

pretha_combined <- tibble(
  trial_id = unique(pretha_spap$trial_id),
  study_id = "PRETHA 2026",
  intervention = "Combined catheter therapy",
  comparator = "Anticoagulation",
  intervention_value = combined_mean(
    pretha_spap$intervention_value, pretha_spap$intervention_n
  ),
  intervention_sd = combined_sd(
    pretha_spap$intervention_value,
    pretha_spap$intervention_sd,
    pretha_spap$intervention_n
  ),
  intervention_n = sum(pretha_spap$intervention_n),
  comparator_value = unique(pretha_spap$comparator_value),
  comparator_sd = unique(pretha_spap$comparator_sd),
  comparator_n = unique(pretha_spap$comparator_n),
  follow_up_hours = 48
)


# Study-level mean differences.
spap_pairwise <- spap_data |>
  filter(!str_detect(study_id, "^PRETHA")) |>
  bind_rows(pretha_combined) |>
  mutate(
    mean_difference = intervention_value - comparator_value,
    se = sqrt(intervention_sd^2 / intervention_n +
                comparator_sd^2 / comparator_n),
    trial_id = factor(trial_id)
  )

print(spap_pairwise, n = Inf, width = Inf)


# Priors are specified in mmHg.
# The Normal(0, 15) prior is centred at no difference and allows
# for relatively large differences in sPAP.
# A half-Normal(0, 5) prior is used for tau.
spap_priors <- c(
  prior(normal(0, 15), class = "Intercept"),
  prior(normal(0, 5), class = "sd", group = "trial_id")
)

spap_fit <- fit_continuous(
  spap_pairwise,
  priors = spap_priors,
  file = "output/spap"
)

# Negative values indicate lower follow-up sPAP.
spap_results <- summarise_continuous(spap_fit) |>
  rename(probability_lower_spap = probability_benefit)

summary(spap_fit)
print(spap_results, n = Inf, width = Inf)




# Outcomes not pooled -----------------------------------------------------

# 30-day readmission: only one eligible trial, with no events in either arm.

# Six-minute walk test: only CANARY provided complete analysable data
# at approximately 3 months.

# Dyspnea and functional status: different scales and missing
# outcome-specific sample sizes.

# Heart rate and systolic blood pressure: insufficient data on
# analysed group sizes.

# Oxygen saturation: only STORM-PE provided complete analysable data.

# Supplemental oxygen: missing group sizes or unsuitable median/IQR data.


# Save results ------------------------------------------------------------

results <- list(
  mortality = mortality_results,
  major_bleeding = major_bleeding_results,
  length_of_stay = los_results,
  clinical_deterioration = clinical_results,
  serious_adverse_events = sae_results,
  rv_lv = rv_lv_results,
  miller_score = miller_results,
  pulmonary_artery_pressure = spap_results
)

saveRDS(results, "output/meta_analysis_results.rds")








# Post hoc sensitivity analyses ------------------------------------------

# Mortality within 30 days or earlier.
# Exclude trials without available short-term mortality data.
mortality_30d_long <- mortality_long |>
  filter(!trial_id %in% c(
    "ULTIMA 2014", "CANARY 2022", "STRATIFY 2026"
  )) |>
  droplevels()

mortality_30d_fit <- fit_binary(mortality_30d_long, "output/mortality_30d")
mortality_30d_results <- summarise_binary(mortality_30d_fit, mortality_30d_long)

print(mortality_30d_results, n = Inf, width = Inf)


# Excluding trials at high risk of bias -----------------------------------

# Retain trials assessed as having some concerns.
rob_trials <- c(
  "ULTIMA 2014",
  "CANARY 2022",
  "STRATIFY 2026",
  "HI-PEITHO 2026",
  "STORM-PE 2026",
  "PRETHA 2026"
)

# All-cause mortality
mortality_rob_long <- mortality_long |>
  filter(trial_id %in% rob_trials) |>
  droplevels()

mortality_rob_fit <- fit_binary(mortality_rob_long, "output/mortality_rob")
mortality_rob_results <- summarise_binary(mortality_rob_fit, mortality_rob_long)

print(mortality_rob_results, n = Inf, width = Inf)


# Clinical deterioration
clinical_rob_long <- clinical_long |>
  filter(trial_id %in% rob_trials) |>
  droplevels()

clinical_rob_fit <- fit_binary(clinical_rob_long, "output/clinical_rob")
clinical_rob_results <- summarise_binary(clinical_rob_fit, clinical_rob_long)

print(clinical_rob_results, n = Inf, width = Inf)


# Sensitivity analyses by risk definition ---------------------------------

# Groups A+B: RV dysfunction and elevated cardiac biomarkers.
mortality_ab_long <- mortality_long |>
  filter(trial_id != "ULTIMA 2014") |>
  droplevels()

mortality_ab_fit <- fit_binary(mortality_ab_long, "output/mortality_ab")
mortality_ab_results <- summarise_binary(mortality_ab_fit, mortality_ab_long)

print(mortality_ab_results, n = Inf, width = Inf)


# Group A: RV dysfunction and elevated troponin.
mortality_a_long <- mortality_long |>
  filter(trial_id %in% c(
    "CANARY 2022", "HI-PEITHO 2026", "Shahidi 2026"
  )) |>
  droplevels()

mortality_a_fit <- fit_binary(mortality_a_long, "output/mortality_a")
mortality_a_results <- summarise_binary(mortality_a_fit, mortality_a_long)

print(mortality_a_results, n = Inf, width = Inf)