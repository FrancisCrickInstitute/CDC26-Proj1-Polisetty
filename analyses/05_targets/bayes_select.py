##########
# this is a quick script to run Stan bayes model on 
# the slide-centred data.
# It's run on HPC with conda env cmdstan_env
##########
import os

import numpy as np
import pandas as pd
import stan  # PyStan 3+ (pip install pystan)


DATASET = "qc"
DATA = f"data/clean/{DATASET}"
OUT = f"results/{DATASET}/05_targets"

df_clean = pd.read_csv(f"{DATA}/slide_centred.csv", index_col=0)
samples = pd.read_csv(f"{DATA}/samples.csv", dtype={"sample_id": str})

cases = samples.loc[samples["group"] == "case", "sample_id"].tolist()

# Try with a 1000 proteins first
df_clean = df_clean.iloc[:100]

protein_names = df_clean.index.tolist()

## 1 indicates case
x = df_clean.columns.isin(cases).astype(int)

stan_data = {
    "P": df_clean.shape[0],          # Number of proteins (up to 20,000)
    "N": df_clean.shape[1],          # Number of patients (70)
    "x": x.tolist(),                 # Group labels (0 = Control, 1 = Case)
    "Y": df_clean.to_numpy()         # Matrix of normalised log2 intensities
}

# ==========================================
# 2. DEFINE THE HIERARCHICAL STAN MODEL
# ==========================================
stan_code = """
data {
  int<lower=1> P;                    // Number of proteins
  int<lower=1> N;                    // Number of patients
  array[N] int<lower=0, upper=1> x;  // 0 = Control, 1 = Case
  matrix[P, N] Y;                    // Normalised log2 intensities
}

parameters {
  vector[P] alpha;                   // Baseline expression (Control)
  vector[P] beta;                    // Log2 fold-change (Case vs Control)
  vector<lower=0>[P] sigma;          // Residual SD per protein

  // Proteome-wide hyperparameters
  real<lower=0> tau_beta;            // Global scale of fold-changes
  real mu_log_sigma;                 // Global mean of log protein SDs
  real<lower=0> tau_log_sigma;       // Global spread of log protein SDs
}

model {
  // Hyperpriors
  tau_beta ~ normal(0, 1);
  mu_log_sigma ~ normal(0, 2);
  tau_log_sigma ~ normal(0, 1);

  // Hierarchical priors across all proteins
  alpha ~ normal(0, 10);
  beta ~ student_t(3, 0, tau_beta);  // Heavy-tailed shrinkage
  log(sigma) ~ normal(mu_log_sigma, tau_log_sigma);

  // Vectorised likelihood per protein
  for (p in 1:P) {
    Y[p] ~ normal(alpha[p] + beta[p] * to_row_vector(x), sigma[p]);
  }
}
"""

# ==========================================
# 3. COMPILE AND RUN MCMC SAMPLING
# ==========================================
# Note: In Jupyter notebooks, use `import nest_asyncio; nest_asyncio.apply()` first
posterior = stan.build(stan_code, data=stan_data, random_seed=42)

# Run 4 chains (1000 warmup + 1000 sampling draws per chain = 4000 total draws)
fit = posterior.sample(num_chains=4, num_samples=1000, num_warmup=1000)

# ==========================================
# 4. EXTRACT POSTERIOR & RANK TOP PROTEINS
# ==========================================
# beta_draws shape: (20000 proteins, 4000 posterior draws)
beta_draws = fit["beta"]

# Calculate posterior summary statistics across the 4000 draws (axis=1)
log2fc_median = np.median(beta_draws, axis=1)
ci_low        = np.percentile(beta_draws, 2.5, axis=1)
ci_high       = np.percentile(beta_draws, 97.5, axis=1)

# Local False Sign Rate (lfsr)
prob_pos = np.mean(beta_draws > 0, axis=1)
prob_neg = np.mean(beta_draws < 0, axis=1)
lfsr     = 1.0 - np.maximum(prob_pos, prob_neg)

# Probability of a biologically meaningful shift (|log2FC| > 0.5)
prob_meaningful = np.mean(np.abs(beta_draws) > 0.5, axis=1)

# Assemble results DataFrame
results_df = pd.DataFrame({
    "protein": protein_names,
    "log2FC_shrunk": log2fc_median,
    "CI_2.5": ci_low,
    "CI_97.5": ci_high,
    "lfsr": lfsr,
    "prob_abs_fc_gt_0.5": prob_meaningful
})

# Filter significant hits (lfsr < 0.05) and rank by shrunk effect magnitude
top_proteins = (
    results_df[results_df["lfsr"] < 0.05]
    .assign(abs_fc=lambda d: d["log2FC_shrunk"].abs())
    .sort_values(by="abs_fc", ascending=False)
    .drop(columns=["abs_fc"])
)

print(f"Found {len(top_proteins)} significant proteins at lfsr < 0.05:")
print(top_proteins.head(20))

os.makedirs(OUT, exist_ok=True)
results_df.to_csv(f"{OUT}/posterior.csv.gz")
