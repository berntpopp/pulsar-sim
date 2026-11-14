//! Cohort count-model parameters fitted to real data (`scripts/fit_expression.py`).

/// Count-model parameters fitted to real data (`scripts/fit_expression.py`).
#[derive(Debug, Clone, Copy)]
pub struct FittedParams {
    /// Library-size log SD.
    pub depth_sdlog: f64,
    /// Batch shift SD.
    pub batch_sd: f64,
    /// Latent factor count.
    pub latent_factors: usize,
    /// First-factor loading SD.
    pub latent_sd: f64,
    /// Loading SD decay per factor.
    pub latent_decay: f64,
    /// Gene confounder-sensitivity log SD.
    pub latent_gene_sdlog: f64,
    /// Sex shift SD.
    pub sex_sd: f64,
    /// Dispersion trend asymptote.
    pub dispersion_a0: f64,
    /// Dispersion trend `1/mu` coefficient.
    pub dispersion_a1: f64,
    /// Dispersion trend exponent.
    pub dispersion_power: f64,
    /// Log-normal dispersion scatter.
    pub dispersion_scatter_sd: f64,
    /// Hypervariable gene fraction.
    pub dispersion_hv_frac: f64,
    /// Hypervariable log shift.
    pub dispersion_hv_shift: f64,
}

/// `GTEx` v8 "Cells - EBV-transformed lymphocytes", fit half (87 of 174 samples, seed 42), simulated
/// method of moments (`scripts/fit_expression.py`). Batch effects are absorbed by the latent factors.
pub const FIT: FittedParams = FittedParams {
    depth_sdlog: 0.262,
    batch_sd: 0.0,
    latent_factors: 20,
    latent_sd: 0.0906,
    latent_decay: 0.777,
    latent_gene_sdlog: 0.825,
    sex_sd: 0.0,
    dispersion_a0: 0.0233,
    dispersion_a1: 2.06,
    dispersion_power: 0.649,
    dispersion_scatter_sd: 1.02,
    dispersion_hv_frac: 0.0528,
    dispersion_hv_shift: 4.29,
};
