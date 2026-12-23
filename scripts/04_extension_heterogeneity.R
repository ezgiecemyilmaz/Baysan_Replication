# ============================================================
# Baysan (2022) | Extension
# Electoral Volatility and Treatment Effect Heterogeneity
# ============================================================


# 1. SETUP ---------------------------------------------------

library(haven)
library(dplyr)
library(fixest)
library(ggplot2)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

ballot <- read_dta("data/for_analysis_allelections_ballot.dta")

neighborhood <- read_dta("data/for_analysis_allelections.dta")


# 2. CONSTRUCT MODERATOR -------------------------------------

# Absolute change in CHP vote share between 2015 elections
# Expressed in percentage points, assuming shares are 0-1

neighborhood <- neighborhood %>%
  mutate(
    volatility = 100 * abs(chp_pct_n_genn - chp_pct_n_genj)
  )

# Examine distribution at the randomization-unit level
summary(neighborhood$volatility)

# Center moderators around neighborhood-level means
mean_volatility <- mean(neighborhood$volatility, na.rm = TRUE)
mean_support <- mean(neighborhood$chp_pct_n_avg, na.rm = TRUE)

ballot <- ballot %>%
  mutate(
    volatility = 100 * abs(chp_pct_n_genn - chp_pct_n_genj),
    volatility_c = volatility - mean_volatility,
    support_c = 100 * (chp_pct_n_avg - mean_support)
  )

# Distribution of electoral volatility
p <- ggplot(neighborhood, aes(x = volatility)) +
  geom_histogram(bins = 30) +
  labs(
    x = "Absolute change in CHP vote share (percentage points)",
    y = "Number of neighborhoods"
  ) +
  theme_minimal()

print(p)

ggsave(
  "output/figures/volatility_distribution.pdf",
  plot = p, width = 7, height = 4
)


# 3. MODEL SPECIFICATION -------------------------------------

controls <- c(
  "num_registered_voters_genn",
  "valid_casts_genn",
  "chp_genj",
  "chp_genn",
  "chp_pct_n_genj",
  "chp_pct_n_genn",
  "turnout"
)

outcomes <- c(
  A = "no_pct_ballot",
  B = "no_cum18_ballot",
  C = "no_buybel19_ballot"
)


# 4. EXTENSION FUNCTION --------------------------------------

estimate_volatility <- function(outcome) {
  
  formula <- as.formula(
    paste(
      outcome,
      "~ treat * volatility_c",
      "+ treat:support_c +",
      paste(controls, collapse = " + "),
      "+ factor(chp_pct_n_avg_quart)"
    )
  )
  
  feols(
    formula,
    data = ballot,
    vcov = ~nn
  )
}


# 5. RUN ALL THREE ELECTIONS ---------------------------------

models <- lapply(outcomes, estimate_volatility)

names(models) <- c(
  "2017 Referendum",
  "2018 Presidential",
  "2019 Mayoral"
)


# 6. DISPLAY RESULTS -----------------------------------------

etable(
  models,
  keep = "treat|volatility",
  digits = 3
)

# Extract volatility interaction estimates
results <- bind_rows(
  lapply(names(models), function(election) {
    
    model <- models[[election]]
    ct <- coeftable(model)
    term <- "treat:volatility_c"
    
    data.frame(
      Election = election,
      Estimate = ct[term, 1],
      SE = ct[term, 2],
      P_Value = ct[term, 4],
      N_Ballot = nobs(model),
      N_Clusters = n_distinct(ballot$nn[obs(model)])
    )
  })
)

print(results)


# 7. SAVE OUTPUTS --------------------------------------------

write.csv(
  results,
  "output/tables/extension_volatility_results.csv",
  row.names = FALSE
)

etable(
  models,
  keep = "treat|volatility",
  digits = 3,
  tex = FALSE,
  file = "output/tables/extension_volatility.txt"
)

# 8. MARGINAL TREATMENT EFFECTS ------------------------------

volatility_grid <- seq(
  quantile(neighborhood$volatility, 0.05, na.rm = TRUE),
  quantile(neighborhood$volatility, 0.95, na.rm = TRUE),
  length.out = 100
)

marginal_effects <- bind_rows(
  lapply(names(models), function(election) {
    
    model <- models[[election]]
    
    b <- coef(model)
    V <- vcov(model)
    
    x <- volatility_grid - mean_volatility
    
    effect <- b["treat"] +
      x * b["treat:volatility_c"]
    
    se <- sqrt(
      V["treat", "treat"] +
        x^2 * V["treat:volatility_c", "treat:volatility_c"] +
        2 * x * V["treat", "treat:volatility_c"]
    )
    
    critical <- qt(
      0.975,
      df = n_distinct(ballot$nn[obs(model)]) - 1
    )
    
    data.frame(
      Election = election,
      Volatility = volatility_grid,
      Effect = 100 * effect,
      Lower = 100 * (effect - critical * se),
      Upper = 100 * (effect + critical * se)
    )
  })
)

marginal_effects$Election <- factor(
  marginal_effects$Election,
  levels = names(models)
)

p_effects <- ggplot(
  marginal_effects,
  aes(x = Volatility, y = Effect)
) +
  geom_ribbon(
    aes(ymin = Lower, ymax = Upper),
    fill = "steelblue",
    alpha = 0.2
  ) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ Election, nrow = 1) +
  labs(
    x = "Historical electoral volatility (pp)",
    y = "Estimated treatment effect (pp)"
  ) +
  theme_minimal()

print(p_effects)

ggsave(
  "output/figures/volatility_marginal_effects.pdf",
  plot = p_effects,
  width = 10,
  height = 4
)

# 9. ROBUSTNESS CHECKS ---------------------------------------

cutoff <- quantile(
  neighborhood$volatility,
  0.95,
  na.rm = TRUE
)

ballot_trimmed <- ballot %>%
  filter(volatility <= cutoff)

robustness_models <- lapply(outcomes, function(outcome) {
  
  formula_main <- as.formula(
    paste(
      outcome,
      "~ treat * volatility_c",
      "+ treat:support_c +",
      paste(controls, collapse = " + "),
      "+ factor(chp_pct_n_avg_quart)"
    )
  )
  
  formula_quartile <- as.formula(
    paste(
      outcome,
      "~ treat * volatility_c +",
      paste(controls, collapse = " + "),
      "+ treat * factor(chp_pct_n_avg_quart)"
    )
  )
  
  list(
    Main = feols(
      formula_main,
      data = ballot,
      vcov = ~nn
    ),
    
    Trimmed = feols(
      formula_main,
      data = ballot_trimmed,
      vcov = ~nn
    ),
    
    Quartile_Interactions = feols(
      formula_quartile,
      data = ballot,
      vcov = ~nn
    )
  )
})

robustness_results <- bind_rows(
  lapply(names(robustness_models), function(panel) {
    
    bind_rows(
      lapply(
        names(robustness_models[[panel]]),
        function(specification) {
          
          model <- robustness_models[[panel]][[specification]]
          ct <- coeftable(model)
          term <- "treat:volatility_c"
          
          data.frame(
            Panel = panel,
            Specification = specification,
            Estimate = ct[term, 1],
            SE = ct[term, 2],
            P_Value = ct[term, 4],
            N_Ballot = nobs(model)
          )
        }
      )
    )
  })
)

print(robustness_results)

write.csv(
  robustness_results,
  "output/tables/extension_volatility_robustness.csv",
  row.names = FALSE
)