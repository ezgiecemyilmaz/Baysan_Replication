# ============================================================
# Baysan (2022) | Extension
# Noncompliance and the exclusion restriction
# ============================================================

# 1. SETUP ---------------------------------------------------
library(haven)
library(dplyr)
library(fixest)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
ballot <- read_dta("data/for_analysis_allelections_ballot.dta")

# 2. MODEL SPECIFICATION -------------------------------------
controls <- c(
  "num_registered_voters_genn", "valid_casts_genn",
  "chp_genj", "chp_genn", "chp_pct_n_genj", "chp_pct_n_genn", "turnout"
)
outcomes <- c("no_pct_ballot", "turnout_ref_ballot")
groups <- c("Overall", paste0("Q", 1:4))

# Retain controls with missing aggression and reach by design.
required <- c("nn", "treat", "chp_pct_n_avg_quart", controls, outcomes)
ref <- ballot[complete.cases(ballot[, required]), ]
stopifnot(all(ref$treat %in% 0:1),
          all(ref$aggression[ref$treat == 1] %in% 0:1))

# Recorded street coverage is the treatment.
# The conversation completion rate 'reach' is a different measure.
ref <- ref %>%
  mutate(canvassed = if_else(treat == 0, 0L, as.integer(aggression == 0)))

# 3. NEIGHBORHOOD DIAGNOSTICS --------------------------------
units <- ref %>%
  count(nn, chp_pct_n_avg_quart, treat, canvassed, name = "Boxes")

stopifnot(nrow(ref) == 3992, nrow(units) == 550, !anyDuplicated(units$nn),
          sum(units$treat) == 100, sum(units$canvassed) == 80,
          all(units$canvassed[units$treat == 0] == 0))

delivery <- units %>%
  group_by(chp_pct_n_avg_quart) %>%
  summarise(Assigned = sum(treat), Canvassed = sum(canvassed),
            Unreachable = sum(treat - canvassed), .groups = "drop") %>%
  arrange(chp_pct_n_avg_quart)

print(delivery)
print(summary(units$Boxes))

# 4. FIRST STAGE, INTENT TO TREAT AND TWO-STAGE LEAST SQUARES --
estimate_cace <- function(group) {
  df <- ref
  x <- controls
  if (group == "Overall") {
    x <- c(x, "factor(chp_pct_n_avg_quart)")
  } else {
    q <- as.integer(sub("Q", "", group))
    df <- filter(ref, chp_pct_n_avg_quart == q)
  }

  clusters <- distinct(df, nn, treat, canvassed)
  G <- nrow(clusters)
  critical <- qt(0.975, G - 1)

  first_formula <- reformulate(c("treat", x), "canvassed")
  first <- feols(first_formula, data = df, vcov = ~nn)
  pi_hat <- unname(coef(first)["treat"])
  stopifnot(is.finite(pi_hat), pi_hat > 0)

  bind_rows(lapply(outcomes, function(y) {
    itt_formula <- reformulate(c("treat", x), y)
    iv_formula <- as.formula(paste(
      y, "~", paste(x, collapse = " + "), "| canvassed ~ treat"
    ))

    reduced <- feols(itt_formula, data = df, vcov = ~nn)
    iv <- feols(iv_formula, data = df, vcov = ~nn)

    # Use the IV covariance matrix for uncertainty in both stages.
    term <- grep("^(fit_)?canvassed$", names(coef(iv)), value = TRUE)
    stopifnot(length(term) == 1)
    itt <- unname(coef(reduced)["treat"])
    cace <- unname(coef(iv)[term])
    se_iv <- sqrt(vcov(iv)[term, term])
    stopifnot(nobs(first) == nobs(iv), nobs(reduced) == nobs(iv),
              abs(cace - itt / pi_hat) < 1e-7)

    data.frame(
      Group = group, Outcome = y, N_Ballot = nobs(iv), N_Neighborhood = G,
      Assigned = sum(clusters$treat), Canvassed = sum(clusters$canvassed),
      First_stage = pi_hat, ITT_pp = 100 * itt, CACE_pp = 100 * cace,
      SE_pp = 100 * se_iv, Lower95_pp = 100 * (cace - critical * se_iv),
      Upper95_pp = 100 * (cace + critical * se_iv),
      P_value = 2 * pt(-abs(cace / se_iv), df = G - 1)
    )
  }))
}

# 5. RUN AND DISPLAY -----------------------------------------
results <- bind_rows(lapply(groups, estimate_cace))
print(results %>% select(Group, Outcome, First_stage, ITT_pp, CACE_pp,
                         Lower95_pp, Upper95_pp), digits = 5, row.names = FALSE)

# 6. SENSITIVITY TO PARTIAL EXPOSURE -----------------
# delta is an assumed effect (percentage points) of assignment among
# neighborhoods coded unreachable. It is not observed. With one-sided
# delivery, the first-stage coefficient on treat for treat - canvassed
# equals 1 - pi_hat. Equivalently, subtract delta * (treat - canvassed)
# from the outcome in percentage points before instrumenting canvassing.
# This does not identify effects of full delivery in unreachable places.
main <- filter(results, Group == "Overall", Outcome == "no_pct_ballot")
sensitivity <- data.frame(Assumed_partial_effect_pp = c(-1, 0, 1)) %>%
  mutate(Implied_CACE_pp = (main$ITT_pp -
           (1 - main$First_stage) * Assumed_partial_effect_pp) /
           main$First_stage)
print(sensitivity, digits = 4, row.names = FALSE)

# 7. SAVE OUTPUTS --------------------------------------------
write.csv(results, "output/tables/cace_2017.csv", row.names = FALSE)
write.csv(delivery, "output/tables/cace_delivery.csv", row.names = FALSE)
write.csv(sensitivity, "output/tables/cace_sensitivity.csv", row.names = FALSE)
