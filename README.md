Here is an updated and completed README file based on the R script and course context you provided.

---

# Actuarial Modeling of Human Mortality: From Raw Data to Insurance Pricing

This project applies the theoretical actuarial concepts from **Chapter 3 (ACTUF404: Assurance vie I)** to a real-world dataset. It demonstrates a complete pipeline, starting from raw demographic data, constructing an empirical life table, fitting and comparing classic mortality models, and finally, using the best-fit model to price a life insurance product.

The analysis is performed using R and is structured to directly follow the theoretical progression of the course, moving from raw data ($D_x$, $E_x$) to probabilities ($q_x$, $p_x$), then to the force of mortality ($\mu_x$), and finally to actuarial present values (APV).

## Data Source

* **Source:** Human Mortality Database (HMD)
* **Country:** Belgium
* **Link:** `https://www.mortality.org/Country/Country?cntr=BEL`

## Files in this Repository

* `data/Deaths_1x1.txt`: Raw data file containing age-specific death counts ($D_x$) for Belgian males.
* `data/Exposures_lexis.txt`: Raw data file containing exposure-to-risk data ($E_x$) for Belgian males.
* `mortality_analysis.R`: The main R script that performs the complete analysis.
* `Images/`: Output directory where all generated plots are saved as PDFs.

## 💻 Requirements

The R script requires the following packages. You can install them using `install.packages(c("package_name", ...))`.

* `readr` (for data loading)
* `dplyr` (for data manipulation)
* `ggplot2` (for all visualizations)
* `scales` (for plot axis scaling)
* `viridis` (for heatmap color palettes)

## 🚀 How to Run the Analysis

1.  Ensure all required R packages (listed above) are installed.
2.  Place the raw data files (`Deaths_1x1.txt`, `Exposures_lexis.txt`) inside a sub-directory named `data/`.
3.  Execute the `main.r` script from your R environment (e.g., RStudio).
4.  The script will:
    * Create an `Images/` directory if it doesn't exist.
    * Save all visualizations as PDFs in the `Images/` directory.
    * Print the fitted model parameters, SSE values, calculated life expectancies, and the final insurance premium to the console.

## 🔬 Methodology Pipeline

The script follows a 6-step process, mirroring the structure of the R code.

### 1. Data Loading and Preparation
The script loads the raw death and exposure data, joins them, and computes the empirical **central death rate ($m_x$)** for each age and year.

### 2. Exploratory Data Visualization
Before modeling, three plots are generated to understand the data:
* **Temporal Trends:** Tracks the mortality improvement over time for key age groups (0, 25, 50, 75).
* **Age Profiles:** Compares the mortality curve (log($m_x$) by age) for different eras (e.g., 1850, 1950, 2022).
* **Heatmap:** Visualizes log($m_x$) by Age and Year, showing the full mortality landscape.

### 3. Empirical Life Table Construction
For a single target year (e.g., 2022), the script builds a life table:
* It converts the central rate $m_x$ to a probability of death $q_x$ using the standard demographic approximation: $q_x = \frac{m_x}{1 + 0.5 \cdot m_x}$.
* It recursively calculates the number of survivors $l_x$ from a radix $l_0 = 100,000$.
* It calculates the number of deaths $d_x = l_x \cdot q_x$.

### 4. Parametric Mortality Model Fitting
This section applies the laws from Chapter 3:
* The empirical **force of mortality ($\mu_x$)** is approximated as $\mu_x \approx -\ln(p_x) = -\ln(1 - q_x)$.
* The following three mortality laws are defined as R functions:
    1.  **De Moivre:** $\mu_x = \frac{1}{\omega - x}$
    2.  **Gompertz:** $\mu_x = \alpha c^x$
    3.  **Gompertz-Makeham:** $\mu_x = A + \alpha c^x$
* The `optim()` function is used to find the best-fitting parameters for each law by minimizing the **Sum of Squared Errors (SSE)** between the empirical $\mu_x$ and the model's $\mu_x$.

### 5. Model Evaluation and Selection
* A comparison plot is generated showing the empirical $\mu_x$ curve against the three fitted models (De Moivre, Gompertz, Gompertz-Makeham).
* As predicted by the course material, the **Gompertz-Makeham** model provides the best visual fit and the lowest SSE, and is therefore selected for the final applications.

### 6. Actuarial Applications
Using the best-fit Gompertz-Makeham parameters, the script calculates:
* **Survival Probability (${}_tp_x$):** A function `t_p_x_gm` is defined based on the formula ${}_tp_x = \exp\left(-\int_{0}^{t} \mu_{x+s} ds\right)$.
* **Complete Life Expectancy ($\hat{e}_x$):** The script numerically integrates the survival function to find $\hat{e}_x = \int_{0}^{\infty} {}_tp_x dt$ for ages 30 and 65.
* **Actuarial Present Value (APV):** The script calculates the Net Single Premium (NSP) for a **€100,000 Whole Life Insurance** policy issued to a 30-year-old, using a 2% interest rate. This is done by summing the discounted probabilities of death for each future year $k$:
    $$\text{APV} = \sum_{k=0}^{\infty} P \cdot v^{k+1} \cdot {}_{k|}q_{30}$$

## 📊 Key Outputs

* **Plots (saved in `Images/`):**
    * `temporal_mortality_trends.pdf`
    * `age_profile_comparison.pdf`
    * `mortality_heatmap.pdf`
    * `model_fitting_comparison.pdf`
* **Console Output:**
    * Fitted parameters (A, $\alpha$, c, $\omega$) and SSE for all three models.
    * Calculated life expectancies $\hat{e}_{30}$ and $\hat{e}_{65}$.
    * The final Net Single Premium (APV) for the insurance product.

## Author

* Djousse Tedongmene Alex