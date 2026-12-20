# Bayesian model diagnostics -----------------------------------------------

library(brms)
library(posterior)
library(dplyr)
library(purrr)
library(bayesplot)
library(ggplot2)
library(patchwork)

dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)


# Primary pairwise models -------------------------------------------------

pairwise_models <- map(c(
  "All-cause mortality" = "output/mortality_random_effects.rds",
  "ISTH major bleeding within 7 days" = "output/major_bleeding_isth_7d.rds",
  "Clinical deterioration" = "output/clinical_deterioration_random_effects.rds",
  "Length of stay" = "output/length_of_stay_converted_median_iqr.rds",
  "Serious adverse events" = "output/serious_adverse_events.rds",
  "RV/LV ratio" = "output/rv_lv_48h.rds",
  "Refined Miller score" = "output/refined_miller_score.rds",
  "sPAP" = "output/spap.rds"
), readRDS)


# Primary NMA models ------------------------------------------------------

nma_models <- map(c(
  "All-cause mortality" = "output/mortality_nma_random_effects.rds",
  "ISTH major bleeding within 7 days" = "output/major_bleeding_nma_random_effects.rds",
  "Clinical deterioration" = "output/clinical_deterioration_nma_random_effects.rds",
  "Length of stay" = "output/los_nma_random_effects.rds",
  "RV/LV ratio" = "output/rvlv_nma_random_effects.rds",
  "Refined Miller score" = "output/miller_nma_random_effects.rds",
  "sPAP" = "output/spap_nma_random_effects.rds"
), readRDS)


# Convergence and sampling diagnostics -------------------------------------

# R-hat < 1.01, bulk and tail ESS >= 400,
# no divergent transitions or maximum treedepth hits.
diagnose_model <- function(fit, name) {
  
  conv <- summarise_draws(as_draws_array(fit))
  nuts <- nuts_params(fit)
  
  tibble(
    model = name,
    max_rhat = max(conv$rhat, na.rm = TRUE),
    min_bulk_ess = min(conv$ess_bulk, na.rm = TRUE),
    min_tail_ess = min(conv$ess_tail, na.rm = TRUE),
    divergences = sum(nuts$Value[nuts$Parameter == "divergent__"]),
    max_treedepth_hits = sum(
      nuts$Parameter == "treedepth__" & nuts$Value >= 15
    )
  ) |>
    mutate(
      satisfactory = max_rhat < 1.01 &
        min_bulk_ess >= 400 &
        min_tail_ess >= 400 &
        divergences == 0 &
        max_treedepth_hits == 0
    )
}

diagnostics <- bind_rows(
  Pairwise = imap_dfr(pairwise_models, diagnose_model),
  NMA = imap_dfr(nma_models, diagnose_model),
  .id = "analysis"
)

print(diagnostics, n = Inf, width = Inf)







# Trace plots -------------------------------------------------------------

# Show treatment effects and heterogeneity parameters.
# Trial-specific baseline coefficients are not plotted.
trace_labels <- c(
  b_treatment = "Treatment effect",
  b_Intercept = "Mean difference",
  b_treatmentUSAT = "USAT",
  b_treatmentCDT = "CDT",
  b_treatmentMT = "MT",
  b_treatmentCombined = "Combined",
  sd_trial_id__treatment = "Heterogeneity",
  sd_trial_id__Intercept = "Heterogeneity",
  sd_study_arm__Intercept = "Arm-level SD"
)

make_traceplot <- function(fit, name) {
  
  draws <- as_draws_array(fit)
  pars <- intersect(names(trace_labels), variables(draws))
  
  mcmc_trace(
    draws,
    pars = pars,
    facet_args = list(
      ncol = length(pars),
      scales = "free_y",
      labeller = as_labeller(trace_labels)
    )
  ) +
    labs(title = name) +
    theme(
      plot.title = element_text(face = "bold", size = 10),
      strip.text = element_text(size = 8),
      axis.text = element_text(size = 7),
      axis.title = element_blank()
    )
}

pairwise_plots <- imap(pairwise_models, make_traceplot)
nma_plots <- imap(nma_models, make_traceplot)


# Supplemental Figure 5: Pairwise trace plots -----------------------------

pairwise_a4 <- wrap_plots(
  pairwise_plots, ncol = 2, guides = "collect"
) &
  theme(legend.position = "bottom")

pairwise_a4


# Supplemental Figure 6: NMA trace plots ----------------------------------

nma_a4_clinical <- wrap_plots(
  nma_plots[1:4], ncol = 1, guides = "collect"
) &
  theme(legend.position = "bottom")

nma_a4_surrogate <- wrap_plots(
  nma_plots[5:7], ncol = 1, guides = "collect"
) &
  theme(legend.position = "bottom")

nma_a4_clinical
nma_a4_surrogate

