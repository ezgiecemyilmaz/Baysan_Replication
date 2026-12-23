# ============================================================
# Baysan (2022) | Extension
# Continuous Treatment Effect Heterogeneity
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

# Historical average CHP vote share in percentage points
# Center at the neighborhood-level mean

mean_support <- mean(
  neighborhood$chp_pct_n_avg * 100,
  na.rm = TRUE
)

neighborhood <- neighborhood %>%
  mutate(
    support = 100 * chp_pct_n_avg,
    support_c = support - mean_support
  )

ballot <- ballot %>%
  mutate(
    support = 100 * chp_pct_n_avg,
    support_c = support - mean_support,
    support_c2 = support_c^2
  )

summary(neighborhood$support)

# Distribution of baseline CHP support
p_distribution <- ggplot(
  neighborhood,
  aes(x = support)
) +
  geom_histogram(bins = 30) +
  labs(
    x = "Historical CHP vote share (%)",
    y = "Number of neighborhoods"
  ) +
  theme_minimal()

print(p_distribution)

ggsave(
  "output/figures/continuous_support_distribution.pdf",
  plot = p_distribution,
  width = 7,
  height = 4
)


# 3. MODEL SPECIFICATION -------------------------------------

# Original baseline controls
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

elections <- c(
  A = "2017 Referendum",
  B = "2018 Presidential",
  C = "2019 Mayoral"
)


# 4. EXTENSION FUNCTION --------------------------------------

estimate_continuous <- function(outcome) {
  
  # Linear treatment-effect heterogeneity
  # The original CHP vote-share controls already span
  # the main effect of average historical CHP support.
  
  formula_linear <- as.formula(
    paste(
      outcome,
      "~ treat + treat:support_c +",
      paste(controls, collapse = " + "),
      "+ factor(chp_pct_n_avg_quart)"
    )
  )
  
  # Quadratic treatment-effect heterogeneity
  formula_quadratic <- as.formula(
    paste(
      outcome,
      "~ treat + support_c2",
      "+ treat:support_c + treat:support_c2 +",
      paste(controls, collapse = " + "),
      "+ factor(chp_pct_n_avg_quart)"
    )
  )
  
  list(
    Linear = feols(
      formula_linear,
      data = ballot,
      vcov = ~nn
    ),
    
    Quadratic = feols(
      formula_quadratic,
      data = ballot,
      vcov = ~nn
    )
  )
}


# 5. RUN ALL THREE ELECTIONS ---------------------------------

models <- lapply(outcomes, estimate_continuous)

linear_models <- lapply(models, function(x) x$Linear)

quadratic_models <- lapply(models, function(x) x$Quadratic)

names(linear_models) <- unname(elections)
names(quadratic_models) <- unname(elections)


# 6. DISPLAY RESULTS -----------------------------------------

cat("\n========== LINEAR MODELS ==========\n")

etable(
  linear_models,
  keep = "^treat",
  digits = 4
)

cat("\n========== QUADRATIC MODELS ==========\n")

etable(
  quadratic_models,
  keep = "^treat",
  digits = 4
)

# Extract coefficients and confidence intervals
results <- bind_rows(
  lapply(names(models), function(panel) {
    
    bind_rows(
      lapply(names(models[[panel]]), function(specification) {
        
        model <- models[[panel]][[specification]]
        ct <- coeftable(model)
        ci <- confint(model, level = 0.95)
        
        terms <- grep(
          "^treat",
          rownames(ct),
          value = TRUE
        )
        
        data.frame(
          Panel = panel,
          Election = elections[[panel]],
          Specification = specification,
          Term = terms,
          Estimate = ct[terms, 1],
          SE = ct[terms, 2],
          P_Value = ct[terms, 4],
          CI_Lower = ci[terms, 1],
          CI_Upper = ci[terms, 2],
          N_Ballot = nobs(model),
          N_Clusters = n_distinct(ballot$nn[obs(model)]),
          R2 = unname(r2(model, "r2")),
          row.names = NULL
        )
      })
    )
  })
)

print(results)


# 7. FORMAL HETEROGENEITY TESTS ------------------------------

# Linear model:
# H0: treatment x historical support = 0
# Quadratic model:
# H0: both treatment x support terms = 0

heterogeneity_tests <- bind_rows(
  lapply(names(models), function(panel) {
    
    linear <- models[[panel]]$Linear
    quadratic <- models[[panel]]$Quadratic
    
    linear_ct <- coeftable(linear)
    quadratic_ct <- coeftable(quadratic)
    
    joint_test <- wald(
      quadratic,
      keep = "^treat:support_c2?$",
      print = FALSE
    )
    
    data.frame(
      Election = elections[[panel]],
      
      Linear_P =
        linear_ct["treat:support_c", 4],
      
      Quadratic_Joint_P =
        unname(joint_test[["p"]]),
      
      Nonlinearity_P =
        quadratic_ct["treat:support_c2", 4]
    )
  })
)

print(heterogeneity_tests)


# 8. MARGINAL TREATMENT EFFECTS ------------------------------

# Restrict visualization to central 90% of baseline support

support_grid <- seq(
  quantile(neighborhood$support, 0.05, na.rm = TRUE),
  quantile(neighborhood$support, 0.95, na.rm = TRUE),
  length.out = 100
)

marginal_effects <- bind_rows(
  lapply(names(models), function(panel) {
    
    bind_rows(
      lapply(names(models[[panel]]), function(specification) {
        
        model <- models[[panel]][[specification]]
        
        b <- coef(model)
        V <- vcov(model)
        
        x <- support_grid - mean_support
        
        # Construct linear combinations of coefficients
        if (specification == "Linear") {
          
          terms <- c(
            "treat",
            "treat:support_c"
          )
          
          L <- cbind(1, x)
          
        } else {
          
          terms <- c(
            "treat",
            "treat:support_c",
            "treat:support_c2"
          )
          
          L <- cbind(1, x, x^2)
        }
        
        # Estimated conditional treatment effects
        effect <- as.vector(
          L %*% b[terms]
        )
        
        # Delta-method standard errors
        se <- sqrt(
          rowSums(
            (L %*% V[terms, terms]) * L
          )
        )
        
        critical <- qt(
          0.975,
          df = n_distinct(ballot$nn[obs(model)]) - 1
        )
        
        data.frame(
          Election = elections[[panel]],
          Specification = specification,
          Support = support_grid,
          Effect = 100 * effect,
          Lower = 100 * (effect - critical * se),
          Upper = 100 * (effect + critical * se)
        )
      })
    )
  })
)

marginal_effects$Election <- factor(
  marginal_effects$Election,
  levels = unname(elections)
)

marginal_effects$Specification <- factor(
  marginal_effects$Specification,
  levels = c("Linear", "Quadratic")
)

p_effects <- ggplot(
  marginal_effects,
  aes(x = Support, y = Effect)
) +
  geom_ribbon(
    aes(ymin = Lower, ymax = Upper),
    fill = "steelblue",
    alpha = 0.2
  ) +
  geom_line(
    color = "steelblue",
    linewidth = 1
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  facet_grid(Specification ~ Election) +
  labs(
    x = "Historical CHP vote share (%)",
    y = "Estimated treatment effect (pp)"
  ) +
  theme_minimal()

print(p_effects)

ggsave(
  "output/figures/continuous_marginal_effects.pdf",
  plot = p_effects,
  width = 10,
  height = 6
)


# 9. SAVE OUTPUTS --------------------------------------------

write.csv(
  results,
  "output/tables/extension_continuous_results.csv",
  row.names = FALSE
)

write.csv(
  heterogeneity_tests,
  "output/tables/extension_continuous_tests.csv",
  row.names = FALSE
)

write.csv(
  marginal_effects,
  "output/tables/extension_continuous_marginal_effects.csv",
  row.names = FALSE
)

etable(
  linear_models,
  keep = "^treat",
  digits = 4,
  tex = FALSE,
  replace = TRUE,
  file = "output/tables/extension_continuous_linear.txt"
)

etable(
  quadratic_models,
  keep = "^treat",
  digits = 4,
  tex = FALSE,
  replace = TRUE,
  file = "output/tables/extension_continuous_quadratic.txt"
)