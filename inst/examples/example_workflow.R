# MAIHDA Package Example Workflow
#
# Part 1 runs the standard analysis with maihda(). One call fits the null model and
# the adjusted model and compares them.
# Part 2 takes the same analysis apart with the functions that work on single models,
# for when you need one model on its own or a comparison of your own.

# Load the package
library(MAIHDA)

# Load example data
data("maihda_sim_data")

# View the data
head(maihda_sim_data)
summary(maihda_sim_data)

# ############################################################################
# Part 1: The standard analysis with maihda()
# ############################################################################

# ============================================================================
# Step 1: Describe the sample and the strata
# ============================================================================
description <- maihda_describe(
  health_outcome ~ age + (1 | gender:race),
  data = maihda_sim_data
)
print(description)

# ============================================================================
# Step 2: Run the analysis
# ============================================================================

# The null model has age and the strata. The adjusted model adds the main effects of
# gender and race. The PCV is the share by which the between-stratum variance falls when
# they enter: the additive part. The sum of the main effects does not explain the rest.
analysis <- maihda(
  health_outcome ~ age + gender + race + (1 | gender:race),
  data = maihda_sim_data
)
print(analysis)

# The same with bootstrap confidence intervals (takes longer)
# analysis <- maihda(
#   health_outcome ~ age + gender + race + (1 | gender:race),
#   data = maihda_sim_data, bootstrap = TRUE, n_boot = 500
# )

# ============================================================================
# Step 3: Summarize the two models
# ============================================================================
print(summary(analysis))                      # null model
print(summary(analysis, which = "adjusted"))  # adjusted model

# ============================================================================
# Step 4: Visualize results
# ============================================================================

# Variance partition coefficient: null model
print(plot(analysis, type = "vpc"))

# Observed vs. shrunken estimates: null model
print(plot(analysis, type = "obs_vs_shrunken"))

# Predicted stratum values with confidence intervals: adjusted model
print(plot(analysis, type = "predicted"))

# Additive and intersectional part of each stratum's effect: adjusted model
print(plot(analysis, type = "effect_decomp"))

# ============================================================================
# Step 5: Tables for a report
# ============================================================================

# Null and adjusted model side by side, and the strata ranked by predicted outcome
results <- maihda_table(analysis)
print(results)

# ############################################################################
# Part 2: The building blocks, one model at a time
# ############################################################################

# ============================================================================
# Step 1: Create intersectional strata
# ============================================================================
strata_result <- make_strata(
  data = maihda_sim_data,
  vars = c("gender", "race"),
  min_n = 5  # Exclude strata with fewer than 5 observations
)

# View stratum information
print(strata_result)

# ============================================================================
# Step 2: Fit a single model
# ============================================================================

# The null model of Part 1
model <- fit_maihda(
  formula = health_outcome ~ age + (1 | stratum),
  data = strata_result$data,
  engine = "lme4",
  family = "gaussian"
)

# View model
print(model)

# ============================================================================
# Step 3: Summarize the model
# ============================================================================

# Basic summary
summary_result <- summary(model)
print(summary_result)

# Summary with bootstrap confidence intervals (takes longer)
# summary_boot <- summary(model, bootstrap = TRUE, n_boot = 500)
# print(summary_boot)

# ============================================================================
# Step 4: Make predictions
# ============================================================================

# predict_maihda() takes a fitted model: this one, or analysis$model (null) and
# analysis$model_adjusted (adjusted) from Part 1.

# Individual-level predictions
pred_individual <- predict_maihda(model, type = "individual")
head(pred_individual)

# Stratum-level predictions
pred_strata <- predict_maihda(model, type = "strata")
print(pred_strata)

# ============================================================================
# Step 5: Compare two models of your own
# ============================================================================

# The adjusted model of Part 1, on the SAME data and strata. Comparing the two is the
# canonical MAIHDA contrast, and calculate_pcv() returns the PCV of Part 1. (Comparing
# models built on DIFFERENT strata definitions would not be a valid PCV.)
model2 <- fit_maihda(
  formula = health_outcome ~ age + gender + race + (1 | stratum),
  data = strata_result$data,
  engine = "lme4"
)
print(calculate_pcv(model, model2))

# The VPC of nested models on the same data and strata, side by side
comparison <- compare_maihda(
  model, model2,
  model_names = c("Null", "Adjusted"),
  bootstrap = FALSE  # Set to TRUE for bootstrap CI
)

print(comparison)

# Plot comparison
plot_comp <- plot(comparison)
print(plot_comp)
