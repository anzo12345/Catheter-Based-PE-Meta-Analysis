# Fixed-effect and prior sensitivity analyses -----------------------------

library(brms)
library(posterior)
library(dplyr)
library(tidyr)
library(purrr)

seed <- 20260824
control <- list(adapt_delta = 0.99, max_treedepth = 15)


# Shared functions --------------------------------------------------------

q3 <- function(x) unname(quantile(x, c(0.025, 0.5, 0.975)))

get_se <- function(data) {
  if ("se" %in% names(data)) return("se")
  if ("se_mean_difference" %in% names(data)) return("se_mean_difference")
  stop("No recognised SE variable.")
}


# Calculate RR from posterior predicted risks.
pairwise_rr <- function(fit) {
  
  draws <- as_draws_df(fit)
  
  # Random-effects models have trial-specific baseline risks.
  if (any(grepl("^b_trial_id", names(draws)))) {
    trials <- levels(fit$data$trial_id)
    
    newdata <- expand_grid(
      trial_id = trials,
      treatment = c(0, 1)
    ) |>
      mutate(trial_id = factor(trial_id, levels = trials))
    
  } else {
    # The pairwise fixed-effect model assumes a common baseline risk.
    newdata <- tibble(treatment = c(0, 1))
  }
  
  newdata$total <- 1L
  
  predictions <- posterior_epred(
    fit, newdata = newdata, re_formula = NA
  )
  
  control_risk <- rowMeans(
    predictions[, newdata$treatment == 0, drop = FALSE]
  )
  
  catheter_risk <- rowMeans(
    predictions[, newdata$treatment == 1, drop = FALSE]
  )
  
  catheter_risk / control_risk
}


# Summarise RR or MD and posterior probability of benefit.
summarise_pairwise <- function(fit, s) {
  
  if (s$type == "binary") {
    x <- pairwise_rr(fit)
    p <- mean(x < 1)
  } else {
    x <- as_draws_df(fit)$b_Intercept
    
    # Reverse RV/LV and Miller score effects so that negative MDs
    # consistently favour catheter treatment in the sensitivity tables.
    if (isTRUE(s$flip)) x <- -x
    
    p <- mean(x < 0)
  }
  
  z <- q3(x)
  
  tibble(estimate = z[2], lower = z[1], upper = z[3], p = p)
}


# Format posterior estimates and 95% credible intervals.
fmt <- function(x, probability = FALSE) {
  out <- sprintf("%.2f (%.2f, %.2f)", x$estimate, x$lower, x$upper)
  
  if (probability) {
    out <- paste0(out, "; P(benefit) = ", sprintf("%.0f%%", 100 * x$p))
  }
  
  out
}

# Primary pairwise models -------------------------------------------------

primary <- list(
  mortality = readRDS("output/mortality_random_effects.rds"),
  major_bleeding = readRDS("output/major_bleeding_isth_7d.rds"),
  clinical = readRDS("output/clinical_deterioration_random_effects.rds"),
  sae = readRDS("output/serious_adverse_events.rds"),
  los = readRDS("output/length_of_stay_converted_median_iqr.rds"),
  rvlv = readRDS("output/rv_lv_48h.rds"),
  miller = readRDS("output/refined_miller_score.rds"),
  spap = readRDS("output/spap.rds")
)


# Outcome-specific model settings.
specs <- list(
  mortality = list(
    outcome = "All-cause mortality", type = "binary", measure = "RR",
    fe = "output/mortality_fixed_effect"
  ),
  major_bleeding = list(
    outcome = "ISTH major bleeding within 7 days", type = "binary", measure = "RR",
    fe = "output/major_bleeding_isth_7d_fixed"
  ),
  clinical = list(
    outcome = "Clinical deterioration", type = "binary", measure = "RR",
    fe = "output/clinical_deterioration_fixed_effect"
  ),
  sae = list(
    outcome = "Serious adverse events", type = "binary", measure = "RR",
    fe = "output/serious_adverse_events_fixed_effect"
  ),
  los = list(
    outcome = "Length of stay", type = "continuous", measure = "MD",
    effect_sd = 3, tau_sd = 2, flip = FALSE,
    fe = "output/length_of_stay_fixed_effect"
  ),
  rvlv = list(
    outcome = "RV/LV ratio reduction within 48 h", type = "continuous", measure = "MD",
    effect_sd = 0.3, tau_sd = 0.1, flip = TRUE,
    fe = "output/rv_lv_48h_fixed_effect"
  ),
  miller = list(
    outcome = "Refined Miller score reduction within 48–96 h",
    type = "continuous", measure = "MD",
    effect_sd = 5, tau_sd = 2, flip = TRUE,
    fe = "output/refined_miller_score_fixed_effect"
  ),
  spap = list(
    outcome = "sPAP within 48 h", type = "continuous", measure = "MD",
    effect_sd = 15, tau_sd = 5, flip = FALSE,
    fe = "output/spap_fixed_effect"
  )
)


# Fixed-effect sensitivity analyses ---------------------------------------
# Fixed-effect NMA models are fitted in G02_NMA.R.

fit_fixed <- function(data, s) {
  
  if (s$type == "binary") {
    
    # Original fixed-effect model with a common baseline risk
    # and a common treatment effect across trials.
    form <- events | trials(total) ~ treatment
    fam <- binomial(link = "logit")
    
    priors <- c(
      prior(normal(-3, 1.5), class = "Intercept"),
      prior(normal(0, 0.5), class = "b", coef = "treatment")
    )
    
  } else {
    
    # Common mean difference without between-study heterogeneity.
    form <- bf(as.formula(paste0(
      "mean_difference | se(", get_se(data), ", sigma = FALSE) ~ 1"
    )))
    
    fam <- gaussian()
    priors <- set_prior(
      paste0("normal(0,", s$effect_sd, ")"),
      class = "Intercept"
    )
  }
  
  brm(
    form,
    data = data,
    family = fam,
    prior = priors,
    chains = 4,
    iter = 6000,
    warmup = 3000,
    cores = 4,
    seed = seed,
    control = control,
    file = s$fe,
    file_refit = "on_change"
  )
}


# Fit fixed-effect models using the same data as the primary analyses.
fe_models <- imap(specs, function(s, key) {
  fit_fixed(primary[[key]]$data, s)
})


# Compare random-effects and fixed-effect estimates.
fe_table <- imap_dfr(specs, function(s, key) {
  tibble(
    Outcome = s$outcome,
    `Effect measure` = s$measure,
    `Random-effects estimate (95% CrI)` =
      fmt(summarise_pairwise(primary[[key]], s)),
    `Fixed-effect estimate (95% CrI)` =
      fmt(summarise_pairwise(fe_models[[key]], s))
  )
})

print(fe_table, n = Inf, width = Inf)






# Prior sensitivity analyses: pairwise -------------------------------------

prior_settings <- function(s) {
  
  if (s$type == "binary") {
    
    # Primary priors:
    # Normal(0, 0.5) for the treatment effect on the log-OR scale.
    # Turner-informed Lognormal(-2.085, 0.775) for tau.
    
    list(
      # Skeptical prior: Normal(0, 0.25).
      # More probability around OR = 1 than in the primary analysis.
      # Half-Normal(0, 0.25) for between-trial heterogeneity.
      skeptical = c(effect_sd = 0.25, tau_sd = 0.25),
      
      # Less informative prior: Normal(0, 1).
      # Allows for larger treatment effects in either direction.
      # Half-Normal(0, 1) allows for greater heterogeneity.
      less_informative = c(effect_sd = 1, tau_sd = 1)
    )
    
  } else {
    
    # Priors for continuous outcomes are specified on the original
    # measurement scale and treatment-effect priors are centred at MD = 0.
    #
    # Primary priors for MD and tau:
    # LOS:          Normal(0, 3)   and half-Normal(0, 2), in days.
    # RV/LV ratio:  Normal(0, 0.3) and half-Normal(0, 0.1).
    # Miller score: Normal(0, 5)   and half-Normal(0, 2).
    # sPAP:         Normal(0, 15)  and half-Normal(0, 5), in mmHg.
    
    list(
      # Halve the primary prior SDs, placing more probability
      # around no treatment effect and low heterogeneity.
      skeptical = c(
        effect_sd = s$effect_sd / 2,
        tau_sd = s$tau_sd / 2
      ),
      
      # Double the primary prior SDs to allow for larger
      # treatment effects and greater heterogeneity.
      less_informative = c(
        effect_sd = s$effect_sd * 2,
        tau_sd = s$tau_sd * 2
      )
    )
  }
}


# Same initial values as in the primary binary models.
# Baseline risk ~3%, OR = 1 and tau = 0.1.
binary_init <- function(data) {
  x <- colnames(model.matrix(~ 0 + trial_id + treatment, data))
  
  function() {
    list(
      b = ifelse(x == "treatment", 0, -3.5),
      sd_1 = array(0.1, 1),
      z_1 = matrix(0, 1, nlevels(data$trial_id))
    )
  }
}


# Fit Bayesian random-effects models with alternative priors ---------------

# Model structure, baseline priors and sampling settings are unchanged.
fit_pairwise_prior <- function(data, s, effect_sd, tau_sd, file) {
  
  if (s$type == "binary") {
    
    form <- events | trials(total) ~
      0 + trial_id + treatment + (0 + treatment | trial_id)
    
    fam <- binomial(link = "logit")
    
    priors <- c(
      # Trial-specific baseline risks: unchanged.
      prior(normal(-3, 1.5), class = "b"),
      
      # Alternative treatment-effect prior on the log-OR scale.
      set_prior(
        paste0("normal(0,", effect_sd, ")"),
        class = "b", coef = "treatment"
      ),
      
      # Half-normal prior for tau, as SD cannot be negative.
      set_prior(
        paste0("normal(0,", tau_sd, ")"),
        class = "sd", group = "trial_id", coef = "treatment"
      )
    )
    
    init <- binary_init(data)
    
  } else {
    
    form <- bf(as.formula(paste0(
      "mean_difference | se(", get_se(data),
      ", sigma = FALSE) ~ 1 + (1 | trial_id)"
    )))
    
    fam <- gaussian()
    
    priors <- c(
      # Alternative prior for the pooled mean difference.
      set_prior(
        paste0("normal(0,", effect_sd, ")"),
        class = "Intercept"
      ),
      
      # Half-normal prior for between-trial heterogeneity.
      set_prior(
        paste0("normal(0,", tau_sd, ")"),
        class = "sd", group = "trial_id"
      )
    )
    
    init <- "random"
  }
  
  brm(
    form,
    data = data,
    family = fam,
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


# Fit both alternative prior specifications for each outcome
# using the same data as in the primary analyses.
prior_models <- imap(specs, function(s, key) {
  
  imap(prior_settings(s), function(p, name) {
    fit_pairwise_prior(
      primary[[key]]$data,
      s,
      effect_sd = p["effect_sd"],
      tau_sd = p["tau_sd"],
      file = paste0("output/", key, "_prior_", name)
    )
  })
})


# Results -----------------------------------------------------------------

pairwise_prior_table <- imap_dfr(specs, function(s, key) {
  tibble(
    Outcome = s$outcome,
    `Effect measure` = s$measure,
    `Primary priors` =
      fmt(summarise_pairwise(primary[[key]], s), TRUE),
    `More skeptical priors` =
      fmt(summarise_pairwise(prior_models[[key]]$skeptical, s), TRUE),
    `Less informative priors` =
      fmt(summarise_pairwise(prior_models[[key]]$less_informative, s), TRUE)
  )
})

print(pairwise_prior_table, n = Inf, width = Inf)






# Prior sensitivity analyses: NMA -----------------------------------------

# Load primary NMA models from G02.
nma_primary <- list(
  mortality = readRDS("output/mortality_nma_random_effects.rds"),
  major_bleeding = readRDS("output/major_bleeding_nma_random_effects.rds"),
  clinical = readRDS("output/clinical_deterioration_nma_random_effects.rds"),
  los = readRDS("output/los_nma_random_effects.rds"),
  rvlv = readRDS("output/rvlv_nma_random_effects.rds"),
  miller = readRDS("output/miller_nma_random_effects.rds"),
  spap = readRDS("output/spap_nma_random_effects.rds")
)


# Reuse outcome-specific settings from the pairwise analyses.
# Baseline priors for continuous outcomes are unchanged from G02.
nma_specs <- specs[names(nma_primary)]

# LOS: Normal(7, 5), specified in days.
nma_specs$los <- c(nma_specs$los, list(
  response = "mean", baseline_mean = 7, baseline_sd = 5
))

# RV/LV ratio reduction: Normal(0.2, 0.3).
nma_specs$rvlv <- c(nma_specs$rvlv, list(
  response = "change", baseline_mean = 0.2, baseline_sd = 0.3
))

# Refined Miller score reduction: Normal(0, 5).
nma_specs$miller <- c(nma_specs$miller, list(
  response = "change", baseline_mean = 0, baseline_sd = 5
))

# sPAP: Normal(45, 20), specified in mmHg.
nma_specs$spap <- c(nma_specs$spap, list(
  response = "mean", baseline_mean = 45, baseline_sd = 20
))


# Bayesian NMA with alternative priors -------------------------------------

# The same alternative treatment-effect and heterogeneity priors
# are used as in the pairwise sensitivity analyses.
fit_nma_prior <- function(data, s, effect_sd, tau_sd, file) {
  
  if (s$type == "binary") {
    
    form <- events | trials(total) ~
      0 + trial_id + treatment + (1 | study_arm)
    
    fam <- binomial(link = "logit")
    
    # Trial-specific baseline risks: unchanged.
    priors <- prior(normal(-3, 1.5), class = "b")
    
  } else {
    
    form <- bf(as.formula(paste0(
      s$response, " | se(se, sigma = FALSE) ~ ",
      "0 + trial_id + treatment + (1 | study_arm)"
    )))
    
    fam <- gaussian()
    
    # Outcome-specific baseline priors on the original measurement scale.
    priors <- set_prior(
      paste0("normal(", s$baseline_mean, ",", s$baseline_sd, ")"),
      class = "b"
    )
  }
  
  # Identify treatment coefficients in the model matrix.
  x <- colnames(model.matrix(~ 0 + trial_id + treatment, data))
  treatment_terms <- x[grepl("^treatment", x)]
  
  # Apply the alternative prior to each treatment effect.
  # Priors are centred at no effect (OR = 1 or MD = 0).
  for (term in treatment_terms) {
    priors <- c(
      priors,
      set_prior(
        paste0("normal(0,", effect_sd, ")"),
        class = "b", coef = term
      )
    )
  }
  
  # Random effects are specified at the study-arm level.
  # The variance of a contrast between two independent arm effects
  # is twice the arm-level variance. Therefore, the arm-level SD
  # is tau / sqrt(2).
  priors <- c(
    priors,
    set_prior(
      paste0("normal(0,", tau_sd / sqrt(2), ")"),
      class = "sd", group = "study_arm"
    )
  )
  
  brm(
    form,
    data = data,
    family = fam,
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


# Fit both alternative prior specifications for each network.
nma_prior_models <- imap(nma_specs, function(s, key) {
  
  imap(prior_settings(s), function(p, name) {
    fit_nma_prior(
      nma_primary[[key]]$data,
      s,
      effect_sd = p["effect_sd"],
      tau_sd = p["tau_sd"],
      file = paste0("output/", key, "_nma_prior_", name)
    )
  })
})


# Posterior results -------------------------------------------------------

# Predict event risks for each treatment across the included trials.
# RR is calculated relative to anticoagulation.
nma_rr <- function(fit) {
  
  trials <- levels(fit$data$trial_id)
  treatments <- levels(fit$data$treatment)
  
  newdata <- expand_grid(
    trial_id = trials,
    treatment = treatments
  ) |>
    mutate(
      trial_id = factor(trial_id, levels = trials),
      treatment = factor(treatment, levels = treatments),
      total = 1L
    )
  
  predictions <- posterior_epred(
    fit, newdata = newdata, re_formula = NA
  )
  
  control_risk <- rowMeans(
    predictions[, newdata$treatment == "AK", drop = FALSE]
  )
  
  map_dfr(setdiff(treatments, "AK"), function(tx) {
    
    rr <- rowMeans(
      predictions[, newdata$treatment == tx, drop = FALSE]
    ) / control_risk
    
    z <- q3(rr)
    
    tibble(
      treatment = tx,
      estimate = z[2], lower = z[1], upper = z[3],
      p = mean(rr < 1)
    )
  })
}


# Extract relative treatment effects for binary and continuous outcomes.
extract_nma <- function(fit, s) {
  
  if (s$type == "binary") return(nma_rr(fit))
  
  draws <- as_draws_df(fit)
  terms <- grep("^b_treatment", names(draws), value = TRUE)
  
  map_dfr(terms, function(term) {
    
    x <- draws[[term]]
    
    # Reverse RV/LV and Miller score effects for presentation.
    if (isTRUE(s$flip)) x <- -x
    
    z <- q3(x)
    
    tibble(
      treatment = sub("^b_treatment", "", term),
      estimate = z[2], lower = z[1], upper = z[3],
      p = mean(x < 0)
    )
  })
}


# Compare primary and alternative prior specifications.
treatment_labels <- c(
  USAT = "USAT vs anticoagulation",
  CDT = "CDT vs anticoagulation",
  MT = "Mechanical thrombectomy vs anticoagulation",
  Combined = "Combined catheter therapy vs anticoagulation"
)

nma_prior_table <- imap_dfr(nma_specs, function(s, key) {
  
  a <- extract_nma(nma_primary[[key]], s)
  b <- extract_nma(nma_prior_models[[key]]$skeptical, s)
  c <- extract_nma(nma_prior_models[[key]]$less_informative, s)
  
  # Ensure the same treatment order under all prior specifications.
  b <- b[match(a$treatment, b$treatment), ]
  c <- c[match(a$treatment, c$treatment), ]
  
  tibble(
    Outcome = s$outcome,
    `Treatment comparison` = unname(treatment_labels[a$treatment]),
    `Effect measure` = s$measure,
    `Primary priors` = fmt(a, TRUE),
    `More skeptical priors` = fmt(b, TRUE),
    `Less informative priors` = fmt(c, TRUE)
  )
})

print(nma_prior_table, n = Inf, width = Inf)
