# ============================================================
# Baysan (2022) | Replication
# Table 2: Treatment Effects on Voter Turnout
# ============================================================


# 1. SETUP ---------------------------------------------------

library(haven)
library(dplyr)
library(fixest)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

# Load ballot-box-level data
ballot <- read_dta("data/for_analysis_allelections_ballot.dta")


# 2. MODEL SPECIFICATION -------------------------------------

# Prespecified neighborhood-level covariates (2015 elections)
controls <- c(
  "num_registered_voters_genn",
  "valid_casts_genn",
  "chp_genj",
  "chp_genn",
  "chp_pct_n_genj",
  "chp_pct_n_genn",
  "turnout"
)

# Outcomes for each panel
outcomes <- c(
  A = "turnout_ref_ballot",    # 2017 referendum
  B = "turn_cum18_ballot",     # 2018 presidential
  C = "turn_buybel19_ballot"   # 2019 metropolitan mayor
)

# Overall sample and quartile-specific subsamples
groups <- c("Overall", "Q1", "Q2", "Q3", "Q4")


# 3. REPLICATION FUNCTION ------------------------------------

replicate_panel <- function(outcome, panel) {
  
  # Overall specification with quartile fixed effects
  formula_overall <- as.formula(
    paste(
      outcome,
      "~ treat +",
      paste(controls, collapse = " + "),
      "+ factor(chp_pct_n_avg_quart)"
    )
  )
  
  # Within-quartile specification
  formula_quartile <- as.formula(
    paste(
      outcome,
      "~ treat +",
      paste(controls, collapse = " + ")
    )
  )
  
  models <- list()
  results <- list()
  
  for (group in groups) {
    
    # Select sample and regression specification
    if (group == "Overall") {
      
      df <- ballot
      formula <- formula_overall
      
    } else {
      
      q <- as.integer(sub("Q", "", group))
      
      df <- ballot %>%
        filter(chp_pct_n_avg_quart == q)
      
      formula <- formula_quartile
    }
    
    # ITT regression with neighborhood-clustered SEs
    model <- feols(
      formula,
      data = df,
      vcov = ~nn
    )
    
    models[[group]] <- model
    
    # Coefficients and clustered standard errors
    b <- coef(model)
    V <- vcov(model)
    se <- sqrt(diag(V))
    
    # Number of clusters in estimation sample
    G <- length(unique(
      df$nn[obs(model)]
    ))
    
    # Summary statistics
    results[[group]] <- data.frame(
      Panel = panel,
      Group = group,
      
      Treatment = unname(b["treat"]),
      Treatment_SE = unname(se["treat"]),
      
      Control_Mean = mean(
        df[[outcome]][df$treat == 0],
        na.rm = TRUE
      ),
      
      N_Ballot = nobs(model),
      N_Neighborhood = n_distinct(df$nn),
      N_Estimation_Neighborhood = G,
      
      R2 = unname(r2(model, "r2"))
    )
  }
  
  list(
    models = models,
    results = bind_rows(results)
  )
}


# 4. RUN ALL THREE PANELS -------------------------------------

replications <- lapply(
  names(outcomes),
  function(panel) {
    replicate_panel(
      outcome = outcomes[[panel]],
      panel = panel
    )
  }
)

names(replications) <- names(outcomes)

# Combine results
table2 <- bind_rows(
  lapply(replications, function(x) x$results)
)


# 5. DISPLAY RESULTS -----------------------------------------

# Three-decimal presentation
table2_display <- table2 %>%
  mutate(
    across(
      c(Treatment, Treatment_SE, Control_Mean, R2),
      ~ round(.x, 3)
    )
  )

print(table2_display, row.names = FALSE)

# Regression tables with clustered standard errors
for (panel in names(replications)) {
  
  cat("\n========== PANEL", panel, "==========\n")
  
  print(
    etable(
      replications[[panel]]$models,
      keep = "^treat$",
      digits = 3
    )
  )
}


# 6. SAVE OUTPUTS --------------------------------------------

# Full numerical results
write.csv(
  table2,
  "output/tables/table2_full_results.csv",
  row.names = FALSE
)

# Rounded table for comparison with published paper
write.csv(
  table2_display,
  "output/tables/table2_rounded.csv",
  row.names = FALSE
)

# Save regression tables for each panel
for (panel in names(replications)) {
  
  etable(
    replications[[panel]]$models,
    keep = "^treat$",
    digits = 3,
    tex = FALSE,
    file = paste0(
      "output/tables/table2_panel", panel, ".txt"
    )
  )
}


# 7. VALIDATE AGAINST PUBLISHED TABLE -------------------------

# Published Table 2 values

published <- data.frame(
  Panel = rep(c("A", "B", "C"), each = 5),
  
  Group = rep(
    c("Overall", "Q1", "Q2", "Q3", "Q4"),
    3
  ),
  
  Treatment = c(
    0.002, 0.000, 0.006,  0.001,  0.002,
    0.001, 0.003, 0.007, -0.004,  0.001,
    0.002, 0.001, 0.016,  0.004, -0.008
  ),
  
  Treatment_SE = c(
    0.001, 0.003, 0.002, 0.002, 0.002,
    0.001, 0.004, 0.004, 0.003, 0.002,
    0.003, 0.006, 0.007, 0.005, 0.003
  ),
  
  Control_Mean = c(
    0.872, 0.857, 0.870, 0.879, 0.882,
    0.870, 0.853, 0.865, 0.879, 0.882,
    0.815, 0.810, 0.816, 0.823, 0.811
  ),
  
  N_Ballot = c(
    3992,  919,  983, 1058, 1032,
    4406, 1015, 1093, 1160, 1138,
    4793, 1096, 1191, 1274, 1232
  ),
  
  N_Neighborhood = rep(
    c(550, 138, 137, 138, 137),
    3
  ),
  
  R2 = c(
    0.401, 0.403, 0.385, 0.301, 0.361,
    0.319, 0.334, 0.305, 0.199, 0.243,
    0.360, 0.383, 0.384, 0.343, 0.338
  )
)

# Compare reported three-decimal values
variables <- setdiff(
  names(published),
  c("Panel", "Group")
)

comparison <- table2_display %>%
  left_join(
    published,
    by = c("Panel", "Group"),
    suffix = c("_R", "_Published")
  )

for (v in variables) {
  
  comparison[[paste0(v, "_Match")]] <-
    comparison[[paste0(v, "_R")]] ==
    comparison[[paste0(v, "_Published")]]
}

match_columns <- paste0(variables, "_Match")

comparison$All_Match <- apply(
  comparison[, match_columns],
  1,
  all
)

# Summary: does each model match the published table?
print(
  comparison[, c("Panel", "Group", "All_Match")],
  row.names = FALSE
)

# Save complete comparison
write.csv(
  comparison,
  "output/tables/table2_validation.csv",
  row.names = FALSE
)

# Display any discrepancies
if (any(!comparison$All_Match)) {
  
  cat("\n========== DISCREPANCIES ==========\n")
  
  print(
    comparison %>%
      filter(!All_Match) %>%
      select(
        Panel,
        Group,
        ends_with("_Match")
      )
  )
}