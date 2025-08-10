library(dplyr)
library(tidyr)
library(glmmTMB)
library(marginaleffects)
library(tinytable)

set.seed(123)

n_id <- 6  # participants per arm
ids <- 1:(2 * n_id)
treatments <- rep(c("Usual care", "Intervention"), each = n_id)

# Two observations per id
data <- expand.grid(
  period = factor(c("base", "3mo"), levels = c("base", "3mo")),
  id = ids
)
data$treat <- rep(treatments, each = 2)

# Mean days by treat and period
mean_matrix <- with(data, ifelse(
  treat == "Usual care" & period == "base", 6,
  ifelse(treat == "Usual care" & period == "3mo", 4,
         ifelse(treat == "Intervention" & period == "base", 5, 2)))
)

# Simulate counts
data$days <- rpois(nrow(data), lambda = mean_matrix)

data <- data |>
  mutate(treat = factor(treat, levels = c("Usual care", "Intervention")))

# Standard model fit ------------------------------------------------------
nb_model <- glmmTMB(days ~ period * treat + (1|id),
                    family = nbinom2,
                    data = data)

## My approach at getting diff in diff in pred means ----------------------
data_pred <- data |>
  bind_cols(pred = predict(nb_model, type = "response"))

data_wide <- data_pred |>
  pivot_wider(id_cols = c(id, treat), values_from = pred, names_from = period) |>
  mutate(diff = `3mo` - base)

# get the mean difference
mean_diff <- data_wide |>
  group_by(treat) |>
  summarise(mean_diff = mean(diff, na.rm = TRUE), .groups = "drop")

frame_diff <- mean_diff |>
  pivot_wider(names_from = treat, values_from = mean_diff) |>
  mutate(DiD = `Intervention` - `Usual care`)

tt(frame_diff)

### (Next step would be bootstrap for CIs for within-arm diffs and DiD)

## Marginal effects solution ----------------------------------------------
marginal_di <- comparisons(
  nb_model,
  newdata = datagrid(treat = c("Usual care", "Intervention")),
  variables = "period"
)

# Within-arm differences table
tt(marginal_di |>
     select(contrast, treat, estimate, std.error, conf.low, conf.high, p.value))

# DiD contrast (Intervention minus Usual care)
tt(hypotheses(marginal_di, "b2 - b1 = 0") |>
     select(estimate, std.error, conf.low, conf.high, p.value))

# Constrained model -------------------------------------------------------
# Model matrix for period * treat
mm <- model.matrix(~ period * treat, data = data)
# Keep only time and interaction
mmAlt <- mm[, c("period3mo", "period3mo:treatIntervention")]

data_pred2 <- data |>
  bind_cols(mmAlt)

# negative binomial mixed model with constrained approach
nb_model_const <- glmmTMB(days ~ mmAlt + (1|id),
                          family = nbinom2,
                          data = data_pred2)

# Predictions and DiD from constrained model (same workflow)
data_pred2 <- data_pred2 |>
  bind_cols(pred = predict(nb_model_const, type = "response"))

data_wide2 <- data_pred2 |>
  pivot_wider(id_cols = c(id, treat), values_from = pred, names_from = period) |>
  mutate(diff = `3mo` - base)

mean_diff2 <- data_wide2 |>
  group_by(treat) |>
  summarise(mean_diff = mean(diff, na.rm = TRUE), .groups = "drop")

frame_diff2 <- mean_diff2 |>
  pivot_wider(names_from = treat, values_from = mean_diff) |>
  mutate(DiD = `Intervention` - `Usual care`)

tt(frame_diff2)

# This is where I failed to reproduce with the marginaleffects package! Any directions here?