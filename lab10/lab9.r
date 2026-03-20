# Load necessary libraries
library(readxl)
library(ggplot2)
library(brms)

# Step 2: Gather and inspect data for adhesion assay

adhesion_data <- read_excel("ECM_Array_188_189_Stardist_Nuclear_Count_2023-01-03.xlsx", sheet = 2)

head(adhesion_data)

ggplot(adhesion_data, aes(x = Counts)) +
  geom_histogram(binwidth = 5, fill = "steelblue", color = "black") +
  theme_minimal() +
  labs(title = "Histogram of Cell Counts", 
       x = "Counts", 
       y = "Frequency")


# ==============================================================================
# Step 3: Fit A Bayesian Regression Model
# ==============================================================================

model_formula <- bf(Counts ~ Genotype + Col1 + Col3 + Col4 + Col5 + Col6 + Fibronectin + Laminin + Vitronectin + Tropoelastin)

# Fit the baseline poisson model
model1 <- brm(
  formula = model_formula,
  data = adhesion_data,
  family = poisson(link = "log"),
  backend = "cmdstanr", 
  cores = 4 
)
model1$model
summary(model1)

# --- Adding Priors ---

# Define the weakly informative priors
prior_main <- c(
  prior(normal(4.5, 3), class = "Intercept"),
  prior(normal(0, 3), class = "b", coef = "Genotype")
)

# Fit the model again
model1_with_priors <- brm(
  formula = model_formula,
  data = adhesion_data,
  family = poisson(link = "log"),
  prior = prior_main,
  backend = "cmdstanr",
  cores = 4
)
summary(model1_with_priors)

# Step 4: Fit Alternative Models

# 1. Define the Interaction Formula
formula_interaction <- bf(Counts ~ Genotype * (Col1 + Col3 + Col4 + Col5 + Col6 + Fibronectin + Laminin + Vitronectin + Tropoelastin))

# 2. Define Priors
prior_interaction <- c(
  prior(normal(0, 3), class = "b", coef = "Genotype:Col1"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Col3"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Col4"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Col5"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Col6"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Fibronectin"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Laminin"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Vitronectin"),
  prior(normal(0, 3), class = "b", coef = "Genotype:Tropoelastin")
)

# 3. Define Prior for the Negative Binomial shape parameter
prior_nb <- c(
  prior(inv_gamma(0.4, 0.3), class = "shape", lb = 0)
)

# --- Fit the 3 New Models ---

# model2: Poisson WITH interactions
model2 <- brm(
  formula = formula_interaction,
  data = adhesion_data,
  family = poisson(link = "log"),
  prior = c(prior_main, prior_interaction),
  backend = "cmdstanr",
  cores = 4
)

# model3: Negative Binomial, NO interactions (additive)
# Note: This uses 'model_formula' from Step 3
model3 <- brm(
  formula = model_formula, 
  data = adhesion_data,
  family = negbinomial(link = "log"),
  prior = c(prior_main, prior_nb),
  backend = "cmdstanr",
  cores = 4
)

# model4: Negative Binomial WITH interactions
model4 <- brm(
  formula = formula_interaction,
  data = adhesion_data,
  family = negbinomial(link = "log"),
  prior = c(prior_main, prior_interaction, prior_nb),
  backend = "cmdstanr",
  cores = 4
)

# Step 5: Analyze the model fits

# 1. Compute leave-one-out cross validation (LOO)
model1 <- add_criterion(model1, "loo", re_loo = TRUE)
model2 <- add_criterion(model2, "loo", re_loo = TRUE)
model3 <- add_criterion(model3, "loo", re_loo = TRUE)
model4 <- add_criterion(model4, "loo", re_loo = TRUE)

# 2. Compare the models based on LOO
model_comparison <- loo_compare(list(
  Additive = model1$criteria$loo,
  Interaction = model2$criteria$loo,
  Additive_NB = model3$criteria$loo,
  Interaction_NB = model4$criteria$loo
))

print(model_comparison)

# 3. Plot the posterior parameter estimates 
library(bayesplot)

plot <- bayesplot::mcmc_areas(
  model4,
  pars = vars(-lp__, -Intercept, -shape), # Hides the intercept and shape from the plot
  prob = 0.8
) +
  theme_bw() +
  ggtitle(
    label = paste0("Posterior distributions"),
    subtitle = "with medians and 80% intervals"
  ) +
  geom_vline(
    xintercept = 0,
    color = "darkgray",
    linewidth = 1.4
  ) +
  scale_x_continuous(
    "Fold Change Nuclei Count",
    breaks = log(c(0.01, 0.1, 1, 10, 100)),
    labels = c("1%", "10%", "1x", "10x", "100x")
  )

# Display
plot

# 4. Test hypotheses
brms::hypothesis(model4, c(
  "Fibronectin > 0",
  "Laminin > 0"
))
