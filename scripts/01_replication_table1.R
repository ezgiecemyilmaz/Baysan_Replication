# ============================================================
# Baysan (2022) | Replication
# Table 1: Treatment Effects on Vote Share
# ============================================================


# 1. SETUP ---------------------------------------------------

library(haven)
library(dplyr)
library(fixest)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

# Load ballot-box-level data
ballot <- read_dta("data/for_analysis_allelections_ballot.dta")


# 2. MODEL SPECIFICATION ------------------------------------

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
  A = "no_pct_ballot",          # 2017 referendum
  B = "no_cum18_ballot",        # 2018 presidential
  C = "no_buybel19_ballot"      # 2019 metropolitan mayor
)


# 3. REPLICATION FUNCTION ------------------------------------

replicate_panel <- function(outcome, panel) {
  
  formula <- as.formula(
    paste(
      outcome,
      "~ script1 + script2 +",
      paste(controls, collapse = " + ")
    )
  )
  
  models <- list()
  results <- list()
  
  for (q in 1:4) {
    
    # Restrict to randomization stratum
    df <- ballot %>%
      filter(chp_pct_n_avg_quart == q)
    
    # ITT regression with neighborhood-clustered SEs
    model <- feols(
      formula,
      data = df,
      vcov = ~nn
    )
    
    models[[paste0("Q", q)]] <- model
    
    # Coefficients and clustered standard errors
    b <- coef(model)
    V <- vcov(model)
    
    se <- sqrt(diag(V))
    
    # Test H0: Policy Outcomes = Checks and Balances
    difference <- b["script1"] - b["script2"]
    
    se_diff <- sqrt(
      V["script1", "script1"] +
        V["script2", "script2"] -
        2 * V["script1", "script2"]
    )
    
    # Number of clusters in estimation sample
    G <- length(unique(
      df$nn[obs(model)]
    ))
    
    t_stat <- difference / se_diff
    
    p_value <- 2 * pt(
      -abs(t_stat),
      df = G - 1
    )
    
    # Summary statistics
    results[[q]] <- data.frame(
      Panel = panel,
      Quartile = paste0("Q", q),
      
      PO = unname(b["script1"]),
      PO_SE = unname(se["script1"]),
      
      CB = unname(b["script2"]),
      CB_SE = unname(se["script2"]),
      
      Control_Mean = mean(
        df[[outcome]][df$treat == 0],
        na.rm = TRUE
      ),
      
      N_Ballot = nobs(model),
      N_Neighborhood = n_distinct(df$nn),
      N_Estimation_Neighborhood = G,
      
      R2 = unname(r2(model, "r2")),
      
      PO_CB_p = unname(p_value)
    )
  }
  
  list(
    models = models,
    results = bind_rows(results)
  )
}


# 4. RUN ALL THREE PANELS ------------------------------------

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
table1 <- bind_rows(
  lapply(replications, function(x) x$results)
)


# 5. DISPLAY RESULTS -----------------------------------------

# Three-decimal presentation
table1_display <- table1 %>%
  mutate(
    across(
      c(PO, PO_SE, CB, CB_SE,
        Control_Mean, R2, PO_CB_p),
      ~ round(.x, 3)
    )
  )

print(table1_display, row.names = FALSE)

# Regression tables with clustered standard errors
for (panel in names(replications)) {
  
  cat("\n========== PANEL", panel, "==========\n")
  
  print(
    etable(
      replications[[panel]]$models,
      keep = c("script1", "script2"),
      digits = 3
    )
  )
}


# 6. SAVE OUTPUTS --------------------------------------------

# Full numerical results
write.csv(
  table1,
  "output/tables/table1_full_results.csv",
  row.names = FALSE
)

# Rounded table for comparison with published paper
write.csv(
  table1_display,
  "output/tables/table1_rounded.csv",
  row.names = FALSE
)

# Save regression tables for each panel
for (panel in names(replications)) {
  
  etable(
    replications[[panel]]$models,
    keep = c("script1", "script2"),
    digits = 3,
    tex = FALSE,
    file = paste0(
      "output/tables/table1_panel", panel, ".txt"
    )
  )
}


# 7. VALIDATE AGAINST PUBLISHED TABLE ------------------------

# Published Table 1 values

published <- data.frame(
  Panel = rep(c("A", "B", "C"), each = 4),
  Quartile = rep(paste0("Q", 1:4), 3),
  
  PO = c(
    0.013, -0.038, 0.017, 0.004,
    0.005, -0.037, 0.019, 0.006,
    -0.006, -0.016, 0.013, 0.000
  ),
  
  PO_SE = c(
    0.028, 0.011, 0.007, 0.004,
    0.028, 0.013, 0.009, 0.004,
    0.027, 0.010, 0.013, 0.007
  ),
  
  CB = c(
    -0.024, -0.030, 0.007, 0.013,
    -0.033, -0.031, 0.014, 0.008,
    -0.011, -0.041, 0.015, 0.012
  ),
  
  CB_SE = c(
    0.028, 0.014, 0.007, 0.006,
    0.025, 0.017, 0.008, 0.006,
    0.024, 0.016, 0.008, 0.008
  ),
  
  Control_Mean = c(
    0.523, 0.635, 0.713, 0.819,
    0.510, 0.612, 0.693, 0.809,
    0.459, 0.555, 0.626, 0.759
  ),
  
  N_Ballot = c(
    919,  983, 1058, 1032,
    1015, 1093, 1160, 1138,
    1096, 1191, 1274, 1232
  ),
  
  N_Neighborhood = rep(c(138, 137, 138, 137), 3),
  
  R2 = c(
    0.284, 0.416, 0.410, 0.665,
    0.286, 0.441, 0.430, 0.626,
    0.199, 0.329, 0.321, 0.667
  ),
  
  PO_CB_p = c(
    0.325, 0.596, 0.246, 0.153,
    0.298, 0.743, 0.685, 0.701,
    0.894, 0.130, 0.863, 0.240
  )
)

# Compare reported three-decimal values
variables <- setdiff(
  names(published),
  c("Panel", "Quartile")
)

comparison <- table1_display %>%
  left_join(
    published,
    by = c("Panel", "Quartile"),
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

# Summary: does each quartile match the published table?
print(
  comparison[, c("Panel", "Quartile", "All_Match")],
  row.names = FALSE
)

# Save complete comparison
write.csv(
  comparison,
  "output/tables/table1_validation.csv",
  row.names = FALSE
)