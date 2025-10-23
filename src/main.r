#####################################################
# ACTUF404 - Assurance-Vie-I
# Description: This script loads HMD data, visualizes raw mortality
#              trends, constructs a life table, fits models, and calculates actuarial values. # nolint
# Author: Alex Djousse Tedongmene
#######################################################

# ---0. Setup: LOAD LIBRARIES AND DEFINE PATHS---

# Install packages if you don't have them
# install.packages(c("readr", "dplyr", "ggplot2", "scales", "viridis"))  # nolint

# Load the libraries
library(readr)
library(dplyr)
library(ggplot2)
library(scales)
library(viridis)

# --- Create Directory for Plots and Define Save Function ---
# Create a directory for images if it doesn't exist
if (!dir.exists("Images")) {
  dir.create("Images")
  cat("--- Created 'Images' directory for storing plots ---\n")
}

# Define a function to save plots as PDF
save_plot_as_pdf <- function(plot, filename, path = "Images") {
  filepath <- file.path(path, paste0(filename, ".pdf"))
  ggsave(filepath, plot, device = "pdf", width = 11, height = 7)
  cat("--- Saved plot to:", filepath, "---\n")
}

# Define the year we want to analyze later in the modeling part
analysis_year <- 2022

# Define relative file paths
deaths_path <- "data/Deaths_1x1.txt"
exposure_path <- "data/Exposures_lexis.txt"

# --- 1. DATA LOADING AND PREPARATION ---

deaths_data_raw <- read_table(deaths_path, skip = 2)
exposure_data_raw <- read_table(exposure_path, skip = 2)

deaths_data <- deaths_data_raw %>%
  select(Year, Age, Male) %>%
  rename(Dx = Male)

exposure_data_period <- exposure_data_raw %>%
  group_by(Year, Age) %>%
  summarise(Ex = sum(Male, na.rm = TRUE), .groups = 'drop') # nolint

# Create a full dataset for visualization (all years)
full_mortality_data <- inner_join(deaths_data, exposure_data_period, by = c("Year", "Age")) %>% # nolint
  mutate(Age = as.integer(gsub("\\+", "", Age))) %>%
  filter(!is.na(Age), Ex > 0) %>%
  # Calculate the central death rate (mx) for visualization
  mutate(mx = Dx / Ex)

cat("--- Successfully loaded and prepared data for all years ---\n")
print(head(full_mortality_data))

# --- 2. DATA VISUALIZATION FRAMEWORK (on raw data) ---
# 2.1 Visualization 1: Temporal Trends for key Age Groups
# Let's see how mortality has improved overtime for infants, young adults, and older adults.  # nolint
plot_temporal_trends <- full_mortality_data %>%
    filter(Age %in% c(0, 25, 50, 75), mx > 0) %>% # nolint
    ggplot(aes(x = Year, y = mx, color = factor(Age))) +
    geom_line(linewidth = 1) +
    scale_y_log10(labels = scales::scientific) +
    labs(title = "Temporal Trends in Male Mortality Rates (mx)",
         subtitle = "Belgium, 1841-2023",
         x = "Year",
         y = "Central Death Rate (mx) - Log scale",
         color = "Age Group") +
    theme_minimal() + # nolint
    theme(legend.position = "bottom")

# Save the plot to the 'Images' folder
save_plot_as_pdf(plot_temporal_trends, "temporal_mortality_trends")

# 2.2 Visualization 2: Age Profile Comparison for Different Eras
# Compare the mortality curve from the past with the present.
plot_age_profiles <- full_mortality_data %>%
  filter(Year %in% c(1850, 1950, 2022), mx > 0) %>%
  ggplot(aes(x = Age, y = mx, color = as.factor(Year))) +
  geom_line(linewidth = 1) +
  scale_y_log10(labels = scientific) +
  labs(
    title = "Comparison of Male Mortality Age Profiles",
    subtitle = "Past vs. Present",
    x = "Age",
    y = "Central Death Rate (mx) - Log Scale",
    color = "Year"
  ) +
  xlim(0, 120) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Save the plot to the 'Images' folder
save_plot_as_pdf(plot_age_profiles, "age_profile_comparison")

# 2.3 Visualization 3: Mortality Heatmap (Age vs. Year)
# This shows the full picture of mortality evolution.
plot_heatmap <- full_mortality_data %>%
  filter(Age <= 100, Year >= 1900) %>% # Filter to make it readable
  ggplot(aes(x = Year, y = Age, fill = log(mx))) +
  geom_tile() +
  scale_fill_viridis(option = "magma", labels = scientific) +
  labs(
    title = "Heatmap of Male Log-Mortality Rates (log(mx))",
    subtitle = "Belgium, 1900-2023",
    x = "Year",
    y = "Age",
    fill = "log(mx)"
  ) +
  theme_minimal()

# Save the plot to the 'Images' folder
save_plot_as_pdf(plot_heatmap, "mortality_heatmap")

# --- 3. CONSTRUCTING THE EMPIRICAL LIFE TABLE (for a specific year) ---

cat("\n--- Now proceeding with modeling for the selected year:", analysis_year, "---\n") # nolint

# Filter the full data to the specific year for modeling
mortality_data_single_year <- full_mortality_data %>%
  filter(Year == analysis_year)

life_table <- mortality_data_single_year %>%
  mutate(
    qx = mx / (1 + 0.5 * mx),
    qx = pmin(qx, 1.0)
  ) %>%
  select(Age, qx)

# Build the life table columns lx and dx
radix <- 100000
life_table$lx <- NA
life_table$lx[1] <- radix
for (i in 2:nrow(life_table)) {
  px_prev <- 1 - life_table$qx[i - 1]
  life_table$lx[i] <- life_table$lx[i - 1] * px_prev
}
life_table <- life_table %>% mutate(dx = lx * qx, px = 1 - qx)

cat("\n--- Generated Empirical Life Table for", analysis_year, "---\n")
print(head(life_table))

# ---4. FITTING PARAMETRIC MORTALITY MODELS ---

cat("\n--- phase 4: Fitting Parametric Mortality Models ---\n")

# 4.1 Prepare Data Fitting
# We fit on the force of mortality, mu_x ~= -log(px)
# Use a reasonable age range (e.g., up to 100) to avoid noisy data at very old ages.  # nolint
fit_data <- life_table %>%
    filter(Age <= 100, px > 0) %>% # nolint
    mutate(mu_emperical = -log(px))

# 4.2 Define Model Functions
mu_demoivre <- function(params, age) 1 / (params[1] - age)
mu_gompertz <- function(params, age) params[1]*params[2]^age  # nolint
mu_gompertz_makeham <- function(params, age) params[1] + params[2]*params[3]^age    # nolint

# 4.3 Define Objective Function (SSE) and Run Optimization
sse <- function(params, model_func, age, emperical_mu) {
    model_mu <- model_func(params, age) # nolint
    if(any(!is.finite(model_mu))) return(1e9)   # nolint
    sum((emperical_mu - model_mu)^2)
}

# --- Fit Gompertz-Makeham ---
gm_fit <- optim(
    par = c(A = 0.0001, alpha = 1e-5, c_val = 1.1), # nolint
    fn = sse, model_func = mu_gompertz_makeham,
    age = fit_data$Age, emperical_mu = fit_data$mu_emperical
)
gm_params <- gm_fit$par

# --- Fit Gompertz ---
g_fit <- optim(
    par = c(alpha= 1e-5, c_val = 1.1), # nolint
    fn = sse, model_func = mu_gompertz,
    age = fit_data$Age, emperical_mu = fit_data$mu_emperical
)
g_params <- g_fit$par

# --- Fit De Moivre ---
dm_fit <- optim(
  par = c(omega = 115),
  fn = sse, model_func = mu_demoivre,
  age = fit_data$Age, emperical_mu = fit_data$mu_emperical,
  method = "L-BFGS-B", lower = c(max(fit_data$Age) + 1)
)
dm_params <- dm_fit$par

cat("\n--- Model Fitting Results ---\n")
cat("G-M Params (A, alpha, c):", gm_params, "\nSSE:", gm_fit$value, "\n")
cat("Gompertz Params (alpha, c):", g_params, "\nSSE:", g_fit$value, "\n")
cat("De Moivre Param (omega):", dm_params, "\nSSE:", dm_fit$value, "\n")

# --- 5. MODEL EVALUATION AND SELECTION ---

cat("\n--- Phase 5: Model Evaluation and Selection ---\n")
# 5.1 Add Fitted Values to Data Frame
fit_data <- fit_data %>%
  mutate(
    mu_gm = mu_gompertz_makeham(gm_params, Age),
    mu_g = mu_gompertz(g_params, Age),
    mu_dm = mu_demoivre(dm_params, Age)
  )

# 5.2 Visualize and Compare
plot_model_comparison <- ggplot(fit_data, aes(x = Age)) +
  geom_line(aes(y = mu_emperical, color = "Empirical"), linewidth = 1.2) +
  geom_line(aes(y = mu_gm, color = "Gompertz-Makeham"), linetype = "dashed") +
  geom_line(aes(y = mu_g, color = "Gompertz"), linetype = "dotted") +
  geom_line(aes(y = mu_dm, color = "De Moivre"), linetype = "dotdash") +
  scale_y_log10(labels = scientific) +
  scale_color_manual(values = c("Empirical" = "black", "Gompertz-Makeham" = "red", "Gompertz" = "blue", "De Moivre" = "green")) +  # nolint
  labs(
    title = "Comparison of Fitted Mortality Models (Log Scale)",
    x = "Age", y = "Force of Mortality (μx)", color = "Model"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

save_plot_as_pdf(plot_model_comparison, "model_fitting_comparison")

cat("\n--- Model Selection: Gompertz-Makeham selected due to lowest SSE and best visual fit. ---\n")  # nolint

# --- 6. ACTUARIAL APPLICATIONS (using Gompertz-Makeham) ---

cat("\n--- Phase 6: Actuarial Applications ---\n")

# 6.1 Define Survival Probability Function (t_p_x)
best_params <- gm_params
t_p_x_gm <- function(t, x, params) {
  A <- params[1]; alpha <- params[2]; c_val <- params[3] # nolint
  integral_val <- A * t + (alpha * c_val^x / log(c_val)) * (c_val^t - 1)
  exp(-integral_val)
}

# 6.2 Calculate Complete Life Expectancy (e_x)
integrand_ex <- function(t, x_val, params) t_p_x_gm(t, x_val, params)
e_30 <- integrate(integrand_ex, lower = 0, upper = Inf, x_val = 30, params = best_params)$value    # nolint
e_65 <- integrate(integrand_ex, lower = 0, upper = Inf, x_val = 65, params = best_params)$value    # nolint

cat("\n--- Calculated Life Expectancies ---\n")
cat("Life Expectancy at age 30:", round(e_30, 2), "years\n")
cat("Life Expectancy at age 65:", round(e_65, 2), "years\n")

# 6.3 Price a Whole Life Insurance Policy (APV)
P <- 100000      # Benefit amount    # nolint
i <- 0.02        # Interest rate
v <- 1 / (1 + i) # Discount factor
age_issue <- 30

APV <- 0 # nolint
# Summation up to a very old age (e.g., 120)
for (k in 0:(120 - age_issue)) {
  k_q_30 <- t_p_x_gm(k, age_issue, best_params) - t_p_x_gm(k + 1, age_issue, best_params)   # nolint
  term_pv <- P * v^(k + 1) * k_q_30
  APV <- APV + term_pv     # nolint
}

cat("\n--- Insurance Pricing ---\n")
cat("Product: €100,000 Whole Life Insurance for a 30-year-old male.\n")
cat("Interest Rate:", i * 100, "%\n")
cat("Net Single Premium (APV) is: €", round(APV, 2), "\n")