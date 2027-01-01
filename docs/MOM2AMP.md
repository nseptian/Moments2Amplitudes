# Moments2Amplitudes Fitting & Analysis Guide (`mom2amp`)

> Upstream moment estimation (Linear Algebra → Positive-Definite Covariance Export → BruFit MCMC `MomentFit`) is documented in [`MOMENTFIT.md`](MOMENTFIT.md).

The **`mom2amp`** framework provides a declarative, YAML-driven system for mass-dependent partial-wave amplitude extraction from acceptance-corrected angular moments $H_\alpha(L, M)$, complete with multi-start `Minuit2` global minimization, MCMC posterior uncertainty propagation, diagnostic plotting, and reflectivity-separated cross sections.

---

## 1. CLI Commands

All `mom2amp` subcommands run via the `mom2amp` task in [`pixi.toml`](../pixi.toml) (or directly via `mom2amp` when installed). The walkthrough below uses [`configs/a2CS_SPiecewise_DBreitWigner.yaml`](../configs/a2CS_SPiecewise_DBreitWigner.yaml) as the end-to-end example (which initializes its $D$-wave from Stage 1 [`configs/a2CS_D_BreitWigner.yaml`](../configs/a2CS_D_BreitWigner.yaml)):

### 1. Validate a Configuration
Check YAML syntax, file paths, wave definitions, and mass binning without running fits:
```bash
mom2amp validate configs/a2CS_SPiecewise_DBreitWigner.yaml
```

### 2. Multi-Start Global Minimum Fit
First run Stage 1 (if not already run) to extract pure $D$-wave $a_2(1320)$ parameters into `logs_a2CS_dbw/`, then run Stage 2 multi-start global minimization across $t$-bins:
```bash
mom2amp fit configs/a2CS_D_BreitWigner.yaml
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml
```
Optional CLI overrides:
```bash
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020 --n-starts 50 --n-threads 12 --run-dir my_run

# Parallel execution across all or specific t-bins:
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin all
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020 t020032 t032050 --tbin-workers 3

# Or run multi-start fit + MCMC propagation in one command:
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --propagate
```

### 3. Display Physics Summary Report
Format and print a physics summary table (separated by resonance parameters, couplings, piecewise waves, and fit statistics) and write reports to `<output_dir>/reports/fit_summary.txt` and `<output_dir>/reports/fit_summary.md`:
```bash
mom2amp summary configs/a2CS_SPiecewise_DBreitWigner.yaml
```
Optional t-bin / run directory overrides:
```bash
mom2amp summary configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020
mom2amp summary configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020 --run-dir logs_a2CS_spiecewise_dbw/t010020
```

### 4. Generate Diagnostic Plots & Moment Comparison
Plot the $\chi^2$ distribution landscape, fitted amplitude magnitudes/phases, and overlay mass-dependent fit moments against experimental unnormalized MCMC moments:
```bash
mom2amp plot configs/a2CS_SPiecewise_DBreitWigner.yaml
```
Optional CLI overrides:
```bash
mom2amp plot configs/a2CS_SPiecewise_DBreitWigner.yaml --n-lowest-chi2 10 --moments L=2
```
Saves publication-ready PNG and PDF figures in `<output_dir>/plots/` and individual moments in `<output_dir>/plots/moments/`.

### 5. Calculate Reflectivity-Separated Cross-Section
Calculate acceptance-corrected yields and differential cross section $\frac{d\sigma}{dt}$ separated by reflectivity for a fitted resonance (e.g. $a_2(1320)$):
```bash
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin all
```
Optional CLI overrides:
```bash
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020 --resonance a2_1320 --t-min 0.1 --t-max 0.2 --luminosity 257.4
```
Or pass explicit run directories:
```bash
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --runs logs_a2CS_spiecewise_dbw/t010020 logs_a2CS_spiecewise_dbw/t020032
```
Saves reports to `<output_dir>/reports/cross_section_{resonance}.txt`, `.md`, `.json`, and publication plots `<output_dir>/plots/{resonance}_CrossSection_vs_t.{png,pdf}`.

### 6. MCMC Posterior Uncertainty Propagation
Propagate experimental uncertainty across MCMC posterior samples using the global minimum best parameters:
```bash
mom2amp propagate configs/a2CS_SPiecewise_DBreitWigner.yaml
```
Optional CLI overrides:
```bash
mom2amp propagate configs/a2CS_SPiecewise_DBreitWigner.yaml --n-workers 8 --target-entries 200 --plot
```

### 7. Precompile ACLiC C++ Libraries
Check, clean, or force recompilation of the `src/` C++ fitting libraries:
```bash
mom2amp compile --force
```

---

## 2. Standard Run Directory Layout

All outputs from fits, reports, plots, and MCMC propagation are organized into a predictable hierarchy managed by `rundir.py`:

```text
<output_dir>/                      # Configured via YAML `multi_start.output_dir` or `--run-dir` (`--output-dir`)
├── fit/                           # Fit outputs and parameters
│   ├── starts/                    # Individual randomized start ROOT files and logs
│   │   ├── start_000001.root
│   │   ├── start_000001.log
│   │   └── ...
│   ├── nominal_best.root          # Lowest-chi2 best fit file (used for summaries and downstream stages)
│   └── nominal_best_params.root   # Extracted best-fit parameters (used for MCMC propagation)
│
├── reports/                       # Human-readable and Markdown reports
│   ├── fit_summary.txt            # Plain ASCII summary table
│   ├── fit_summary.md             # GitHub-flavored Markdown summary report
│   └── fit.log                    # Combined driver execution log
│
├── plots/                         # Generated figures
│   ├── chi2_distribution.png     # High-resolution PNG of chi2 distribution across starts
│   └── chi2_distribution.pdf     # Vector PDF for publication/presentation
│
├── mcmc_fits/                     # Individual worker fit outputs during MCMC propagation
│   └── worker_*.root
│
└── config.yaml                    # Frozen copy of configuration used for the run
```

---

## 3. Two-Stage Fitting Workflow

In photoproduction of two pseudoscalar mesons (e.g. $\gamma p \to \eta\pi^0 p$), higher moments like $H_4$ are purely dominated by spin $J \ge 2$ amplitudes ($D$-wave), with zero contribution from $S$-wave ($J=0$) or $P$-wave ($J=1$). This enables a robust, decoupled **Two-Stage Analysis**:

```text
 ┌────────────────────────────────────────────────────────────────────┐
 │ Stage 1: Fit Pure D-wave Breit-Wigner to H4 across t-bins          │
 │ • Config: configs/a2CS_D_BreitWigner.yaml                          │
 │ • Extract clean resonance parameters: M(a2), Gamma(a2)             │
 │ • Output: logs_a2CS_dbw/{tbin}/fit/nominal_best.root               │
 └──────────────────────────────────┬─────────────────────────────────┘
                                    │
                                    │ Initialize D-wave (init.strategy: "from_file")
                                    ▼
 ┌────────────────────────────────────────────────────────────────────┐
 │ Stage 2: Fit S-wave Piecewise + D-wave to H0, H2, H4               │
 │ • Config: configs/a2CS_SPiecewise_DBreitWigner.yaml                │
 │ • S-wave: Mass-independent magnitude/phase per bin                 │
 │ • D-wave: Initialized/fixed from Stage 1 best fit                  │
 │ • Output: logs_a2CS_spiecewise_dbw/{tbin}/fit/nominal_best.root    │
 └────────────────────────────────────────────────────────────────────┘
```

### Stage 1: D-Wave Breit-Wigner Fit (`configs/a2CS_D_BreitWigner.yaml`)
Fits only $H_4$ moments (`included_L: [4]`) with $L=2$ barrier Breit-Wigner and `poly_order: -1` (disabling polynomial background):
```bash
mom2amp fit configs/a2CS_D_BreitWigner.yaml
```

### Stage 2: S-Piecewise + D-Breit-Wigner Fit (`configs/a2CS_SPiecewise_DBreitWigner.yaml`)
Fits $H_0, H_2, H_4$ moments (`included_L: [0, 2, 4]`). The $D$-wave resonance parameters are initialized directly from Stage 1:
```yaml
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "barrier_breit_wigner"
    barrier: true
    barrier_l: 2
    barrier_radius: 5.0677
    formula: "sqrt(rho_system) * barrier_bw_etapi(k, M, width, 2)"
    parameters: ["k", "M", "width"]
    poly_order: -1
    resonances:
      - name: "a2_1320"
        mass: 1.318
        width: 0.107
        mass_fixed: true
        width_fixed: true
        mass_limits: [1.20, 1.45]
        width_limits: [0.05, 0.25]
        phase: 0.0
        phase_fixed: true
        shared_phase: true
    init:
      strategy: "from_file"
      file_path: "logs_a2CS_dbw/{tbin}/fit/nominal_best.root"
```
Run Stage 2 with:
```bash
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml
```

---

## 4. Configuration File Reference (`config.yaml`)

### Example: Piecewise S-waves + D-wave Breit-Wigner
```yaml
project:
  name: "EtaPi0_SPiecewise_DBreitWigner"
  description: "Stage 2: Piecewise S-wave + D-wave Breit-Wigner fit"

# Dataset moments and covariance settings
dataset:
  moments_dir: "/path/to/MomentFit"
  t_bin: "t010020"       # Configurable t-bin directory (e.g. t010020, t020032, or index 0..4)
  results_filename: "ResultsBruMcmcFixedCovariance.root"
  bin_prefix: "Mpi0eta"
  var_bin_prefix: ""
  mass_bins:
    min: 1.04
    max: 1.72
    step: 0.04
  use_covariance: true

# Moments included in chi2 calculation
chi2:
  included_L: [0, 2, 4]  # H0, H2, H4 moments
  max_l: 4

# Wavesets and parameter initialization
waves:
  # L=0: Piecewise (mass-independent per mass bin)
  - l: 0
    name: "S-wave"
    type: "piecewise"
    init:
      strategy: "random"
      magnitude:
        strategy: "random"
        min: 0.0
        max: 350.0           # Calibrated above S-wave a0(980) peak (~314)
      phase:
        strategy: "random"   # Initial draw in [-pi, pi], kept unbounded in Minuit (no hard wall)
        min: -3.14159265
        max: 3.14159265
        fixed: false

  # L=1: P-wave fixed to 0
  - l: 1
    name: "P-wave"
    type: "piecewise"
    init:
      fixed_zero: true

  # L=2: D-wave Breit-Wigner
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "breit_wigner"
    formula: "k / (M^2 - s - i * M * width)"
    parameters: ["k", "M", "width"]
    poly_order: -1  # Disabled polynomial background
    resonances:
      - name: "a2_1320"
        mass: 1.318
        width: 0.105
        mass_fixed: false
        width_fixed: false
        mass_limits: [1.20, 1.45]
        width_limits: [0.05, 0.25]
        phase: 0.0
        phase_fixed: true
        shared_phase: true    # true / "reflectivity" (2), "l" (1), or false (0 = no globalphase)
    init:
      strategy: "from_file"
      file_path: "logs_dbw/fit/nominal_best.root"
      spread: 0.25           # Perturb loaded couplings/phases across multi-start seeds (optional)
      coupling:
        strategy: "random"   # Defaults for random/missing couplings: [-80, 80] (or poly_scale/poly_growth)
        min: -80.0
        max: 80.0

# Numerical Minimizer Settings (Minuit2)
minimizer:
  algorithm: "Minuit2"
  strategy: 1
  tolerance: 1.0e-3
  max_calls: 1000000
  print_level: 0
  reject_at_limit: true      # Mark fit as not converged if any free parameter stops at its limit
  limit_tolerance: 1.0e-5    # Relative distance to [lower, upper] considered "at limit"
  timeout: null              # Optional per-seed ROOT fit timeout in seconds (null/0 = unlimited)

# Multi-Start Randomized Central Minimum Search
multi_start:
  enabled: true
  n_starts: 100              # Total trials (used if seed_range not set)
  seed_range: [1, 100]       # Optional explicit [start, end] seed range (e.g. [5001, 10000] or "5001:10000")
  seed_start: 1              # Or specify starting seed (1-based, inclusive)
  seed_end: 100              # Or specify ending seed (inclusive)
  skip_existing: false       # Skip seeds whose fit output already exists in fit/starts/
  n_threads: 8
  n_tbin_workers: 3          # Concurrent t-bins during multi-t-bin runs (optional)
  output_dir: "logs_spiecewise"
  plateau_delta_chi2: 0.05
  seed_offset: 1
  n_lowest_chi2: 10

# Moment & Amplitude Plotting Settings
plotting:
  enabled: true
  style: "default"           # "default", "LHCb1", "LHCb2", "ROOT", "ATLAS", "CMS", "ALICE", or "DUNE"
  n_lowest_chi2: 10          # Number of lowest chi2 fit curves to draw
  draw_best_fits: true       # Overlay best fit curves on data moments
  unnormalized_moments_file: "/path/to/UnnormalizedMoments_vs_Mass.root" # (optional, auto-detected)
  reference_amplitude: "a_2_2" # Optional anchor amplitude for relative phase plots (alias: anchor_amplitude)
  moments: ["all"]           # "all", "L=2", "L=4", or list: ["H_0_0_0", "H_0_2_0"]
  formats: ["png", "pdf"]
  moments_vs_t: true         # Side-by-side 1 x N_tbins moment comparison plots
  moments_vs_t_sharey: false
  amplitudes_vs_t: true      # Side-by-side 1 x N_tbins partial wave intensity & phase comparison plots
  amplitudes_vs_t_sharey: false
  show_grid: false           # Enable/disable background axis grids
  show_phase_ambiguity: true # Overlay reflected (pi - delta) phase branch
  distributions: true        # 1D posterior distributions of MCMC parameters and yields
  distribution_bins: 50      # Histogram bins for 1D MCMC posterior distributions
  overview_bins: 35          # Histogram bins for overview panels
  chi2_landscape_bins: 60    # Histogram bins for multi-start Chi2 landscape plots

# Reflectivity-Separated Resonance Cross-Section Settings
cross_section:
  enabled: true
  resonance: "a2_1320"      # Target resonance name from waves[].resonances
  branching_ratio: 0.0565   # Total BR: BR(res -> final state) * BR(final state decay)
  luminosity: 257.4         # Integrated luminosity in pb^-1
  luminosity_unit: "pb^-1"  # "pb^-1" (factor 1e6 to mub^-1), "mub^-1", or "nb^-1"
  t_min: 0.1                # Minimum -t in GeV^2 (auto-detected from run directory if omitted)
  t_max: 0.2                # Maximum -t in GeV^2
  delta_t: 0.1              # Optional explicit bin width Delta t in GeV^2
  mass_limits: [0.8, 2.0]   # Integration limits [m_min, m_max] in GeV
  mass_bin_width: 0.04      # Optional explicit mass bin width (auto-detected if omitted)
  has_kinematic: true       # Include channel rho_system(m) factor in |A(m)|^2 integral
  has_barrier: true         # Include Blatt-Weisskopf barrier & width model
  barrier_l: 2              # Orbital angular momentum L for barrier factor
  barrier_radius: 5.0677    # Barrier radius R in GeV^-1 (~1 fm)
  theoretical_model_file: "data/theory_pred/Bands_TMD_A2_cs.txt" # Optional theoretical model band file for multi-t plots
  plot_theoretical_model: true   # Overlay theoretical model band on cross-section vs -t plots
  external_values_file: "data/external_values/Phase1_A2_cs.txt" # Optional external measurement file for multi-t plots
  plot_external_values: true     # Overlay external published values
  mcmc_file: null           # Optional explicit MCMC propagated ROOT file
  propagate_mcmc: true      # Propagate MCMC parameter posteriors into cross section

# MCMC Uncertainty Propagation
mcmc_propagation:
  enabled: true
  mcmc_tree_path: "/path/to/Moments.out/nominal/Mpi0eta1.320000_t010030_/ResultsBruMcmcFixedCovariance.root"
  burn_in: 0
  max_entries: 200
  stride: 1
  n_workers: 8
  output_file: "mcmc_propagation_spiecewise_results.root"
  log_dir: "logs_spiecewise/mcmc_fits"
  timeout: null              # Optional per-worker MCMC propagation timeout in seconds (null/0 = unlimited)
```

---

## Two-Pseudoscalar System Configuration

The top-level `system` block names the analyzed channel and defines its mass and
momentum-transfer variables plus the two daughter masses. Use
`sqrt(rho_system)` in a resonance formula to multiply the amplitude by the
channel's two-body phase-space factor; the same masses are used by cross-section
integration and plotting.

For example, [`configs/f2CS_D_BreitWigner.yaml`](../configs/f2CS_D_BreitWigner.yaml)
configures the Pi0Pi0 system and discovers the available mass bins separately
for each t-bin:

```yaml
system:
  name: "Pi0Pi0"
  mass_variable: "Pi0Pi0_M"
  t_variable: "tDist"
  daughters:
    - {name: "Pi0", mass: 0.1349768}
    - {name: "Pi0", mass: 0.1349768}

dataset:
  bin_layout: "flat_mass_t"
  var_bin_prefix: "{t_bin}"
  yield_branch: "Yld_PWA"
  mass_bins:
    min: 1.06
    max: 1.58
    discover: true
```

Wait for the data copy to finish before launching a fit: discovered bins are
resolved from the result directories at runtime and may change while files are
still arriving. Validate and preview the F2 workflow with:

```bash
mom2amp validate configs/f2CS_D_BreitWigner.yaml
```

`mom2amp fit` does not provide a `--dry-run` option; validation is the safe
pre-fit check.

---

## 5. Covariance Matrix Extraction, Inversion, & Robust Singular Fallback

### Moment Covariance Calculation from MCMC Trees
Covariance matrices are computed directly from the BruFit `MCMCTree` saved in `ResultsBruMcmcCovariance.root` / `ResultsBruMcmcFixedCovariance.root` using `m2pw::MomentHelper::ComputeMCMCCovariance`:
1. Physical unnormalized moment samples are calculated per MCMC step $j$:
   $$H_{i, j} = \frac{Y_j \cdot h_{i, j}}{\eta}, \quad H_{0, j} = \frac{2 Y_j}{\eta}$$
   where $Y_j$ is the acceptance-corrected event yield, $h_{i, j}$ are normalized spherical harmonic moments, and $\eta$ is the phase-space acceptance integral.
2. The empirical sample covariance matrix across $N$ posterior samples is:
   $$V_{ik} = \frac{1}{N - 1} \sum_{j=1}^N (H_{i, j} - \bar{H}_i)(H_{k, j} - \bar{H}_k)$$

### Full Covariance vs. Diagonal Weighting
In the YAML configuration under `dataset`:
- `use_covariance: true` (default): Uses the full inverse covariance matrix $W = V^{-1}$ per mass bin:
  $$\chi^2 = \sum_{\text{bins}} (\vec{H}^{\text{meas}} - \vec{H}^{\text{theo}})^T V^{-1} (\vec{H}^{\text{meas}} - \vec{H}^{\text{theo}})$$
- `use_covariance: false`: Uses only the diagonal variance terms ($W_{ii} = 1/\sigma_i^2$), ignoring correlations.

### Handling Singular Matrices & Automatic Fallback
When fitting a subset of angular moments (such as fitting only $H_4$ in Stage 1 without $H_0, H_2$), the corresponding covariance submatrix may be rank-deficient or ill-conditioned ($\det(V) \approx 0$).
`m2pw::Chi2Engine` handles this automatically:
- LU decomposition inversion (`TDecompLU`) errors are intercepted cleanly via ROOT error suppression (`gErrorIgnoreLevel = kBreak`).
- If inversion fails or $\det(V) \le 0$, `Chi2Engine` logs:
  ```text
  [FIT][CHI2] mass_bin=1.06 covariance_matrix_singular (det=0) fallback_to_diagonal
  ```
- It automatically falls back to diagonal weighting $W_{ii} = 1/\sigma_i^2$, allowing `Minuit2` minimization to proceed cleanly without stalling.

---

## 6. Polynomial Background Deactivation (`poly_order: -1`)

For clean resonance parameter extraction (e.g., measuring pure $a_2(1320)$ mass and width in Stage 1), an empirical polynomial background is unnecessary and can introduce artificial parameter correlations.

Setting `poly_order: -1` in the YAML configuration deactivates the polynomial contribution across all layers:
1. **Model Line Shape**: In `MassDependentFunction`, `hasPoly = (_PolyOrder >= 0)` evaluates to `false`, fixing the polynomial amplitude strictly to $A_{\text{poly}} \equiv 0$.
2. **Minuit Parameter Registry**: `ParameterManager::BuildParamTypesForWave` skips allocating polynomial parameters (`m_threshold`, `m_expansion`, `re_*`, `im_*`), minimizing only the physical resonance parameters ($k, M, \Gamma$).
3. **Summary Filtering**: `mom2amp summary` automatically identifies `poly_order: -1` and omits polynomial entries from ASCII and Markdown summary tables.

---

## 7. Explicit & Custom Mass-Dependent Model Formulas

The framework compiles explicit mathematical formulas declared in YAML directly into fast C++ lambdas evaluated during `Minuit2` minimization.

### Supported Built-in Formulas
Formulas in YAML should be written using built-in lineshape functions (`bw`, `flatte`, `barrier_bw_etapi`, etc.) rather than raw complex denominator algebra so multi-resonance combinations compose cleanly into C++ evaluators:

* **Breit-Wigner**:
  ```yaml
  model: "breit_wigner"
  formula: "bw(k, M, width)"
  parameters: ["k", "M", "width"]
  ```
* **Realistic Breit-Wigner with Kinematic Phase-Space Factor** (JPAC PRD 100, 054017):
  Multiplies the Breit-Wigner lineshape by $\sqrt{\rho_{\text{system}}(m)}$ (using `system.daughters` masses) or $\sqrt{\rho_{\eta\pi}(m)}$ so the physical amplitude vanishes smoothly at the reaction threshold:
  ```yaml
  model: "breit_wigner"
  formula: "sqrt(rho_system) * bw(k, M, width)"
  parameters: ["k", "M", "width"]
  ```
  *(See `configs/a2CS_D_TwoBreitWigner_Kinematic.yaml` for kinematic phase-space usage without barrier factors.)*
* **Relativistic Blatt-Weisskopf Breit-Wigner with Centrifugal Barrier Factors**:
  Incorporates the Blatt-Weisskopf centrifugal barrier ratio $B_L(q, R)/B_L(q_0, R)$ in the numerator and either the energy-dependent dynamic width $\Gamma_L(m) = \Gamma_0 (M_0/m)(q/q_0)[B_L(q, R)/B_L(q_0, R)]^2$ or constant width $\Gamma_0$ in the denominator (default $R = 5.0677\ \text{GeV}^{-1} \approx 1\ \text{fm}$):
  ```yaml
  model: "barrier_breit_wigner"
  barrier: true
  barrier_l: 2
  barrier_radius: 5.0677
  formula: "sqrt(rho_system) * barrier_bw_etapi(k, M, width, 2)"
  parameters: ["k", "M", "width"]
  ```
  *(See `configs/a2CS_D_BreitWigner.yaml` and `configs/a2CS_SPiecewise_DBreitWigner.yaml`; `barrier_bw(...)` is an alias for `barrier_bw_etapi(...)`.)*
  Additional barrier BW helper variants supported inside `formula`:
  - `peak_barrier_bw_etapi(k, M, width, L)`: multiplies numerator by $M_0 \Gamma_0$ (peak-normalized, dynamic $\eta\pi$ width).
  - `const_barrier_bw_etapi(k, M, width, L)`: uses constant total width $\Gamma_0$ in the denominator while keeping $B_L(q, R)/B_L(q_0, R)$ in the numerator.
  - `peak_const_barrier_bw_etapi(k, M, width, L)`: combines peak normalization ($M_0 \Gamma_0$ in numerator) with constant total width $\Gamma_0$ in the denominator and $B_L(q, R)/B_L(q_0, R)$ in the numerator (used for broad multi-channel states such as $a_2(1700)$ and $\pi_1(1600)/\pi_1(1400)$ in `configs/SPiecewise_DTwoBreitWigner_FitA21700.yaml`, `configs/SFlattePolyOrder2_FitGEtaPi_FitGKK_PPi11600_DTwoBreitWigner_FitA21700_FromL4.yaml`, and `configs/SFlattePolyOrder2_FitGEtaPi_FitGKK_PPi11400_DTwoBreitWigner_FitA21700_FromL4.yaml`).
* **Coherent Sum of Two Barrier Breit-Wigners** ($a_2(1320) + a_2(1700)$):
  ```yaml
  model: "barrier_two_breit_wigner"
  barrier: true
  barrier_l: 2
  barrier_radius: 5.0677
  formula: "sqrt(rho_system) * (barrier_bw_etapi(k1, Mass1, Width1, 2) * exp(i * phase1) + peak_const_barrier_bw_etapi(k2, Mass2, Width2, 2) * exp(i * phase2))"
  parameters: ["k1", "Mass1", "Width1", "phase1", "k2", "Mass2", "Width2", "phase2"]
  ```
  *(See `configs/a2CS_published_model.yaml` and `configs/a2CS_SFlattePoly_PBreitWigner_DTwoBreitWigner.yaml`.)*
* **Coherent Sum of Two Breit-Wigners**:
  *(See `configs/d_two_breit_wigner.yaml` and `configs/a2CS_D_TwoBreitWigner_Kinematic.yaml`.)*
  ```yaml
  model: "two_breit_wigner"
  formula: "sqrt(rho_system) * (bw(k1, Mass1, Width1) + bw(k2, Mass2, Width2) * exp(i * phase))"
  parameters: ["k1", "Mass1", "Width1", "k2", "Mass2", "Width2", "phase"]
  ```
* **Flatté (Coupled-Channel)**:
  *(See `configs/s_flatte_d_bw.yaml` and `configs/SFlattePolyOrder2_FitGEtaPi_FitGKK_DTwoBreitWigner_FitA21700_FromL4.yaml`.)*
  ```yaml
  model: "flatte"
  formula: "sqrt(rho_system) * flatte(k, Mass, g_etapi, g_KK, g_etaprimepi) * exp(i * phase)"
  parameters: ["k", "Mass", "g_etapi", "g_KK", "g_etaprimepi", "phase"]
  ```
  *(Calls `m2pw::MassDependentFunction::Flatte` with $\eta\pi$, $K\bar{K}$, and $\eta'\pi$ phase-space factors; negative `g_KK` or `g_etaprimepi` selects fixed CBAR coupling ratios.)*
* **Flatté + Breit-Wigner** ($a_0(980) + a_0(1450)$):
  *(See `configs/SFlatteBW_FitGEtaPi_FitGKK_DTwoBreitWigner_FitA21700_FromL4.yaml`.)*
  ```yaml
  model: "flatte_breit_wigner"
  formula: "sqrt(rho_system) * (flatte(k_fl, MassFlatte, g_etapi, g_KK, g_etaprimepi) * exp(i * phase_flatte) + bw(k_bw, MassBW, WidthBW) * exp(i * phase_bw))"
  parameters: ["k_fl", "MassFlatte", "g_etapi", "g_KK", "g_etaprimepi", "k_bw", "MassBW", "WidthBW", "phase_flatte", "phase_bw"]
  ```

### Custom User Formulas
Compose custom mathematical expressions using the built-in lineshape functions (`bw`, `peak_bw`, `flatte`, `barrier_bw_etapi`, `peak_const_barrier_bw_etapi`, `rho_system`, `exp(i * ...)`) directly with `model: "custom"`:
```yaml
waves:
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "custom"
    formula: "sqrt(rho_system) * bw(k, M, width) * exp(i * phase)"
    parameters: ["k", "M", "width", "phase"]
    resonances:
      - name: "a2_custom"
        mass: 1.318
        width: 0.105
        mass_limits: [1.20, 1.45]
        width_limits: [0.05, 0.25]
```

### Gaussian Parameter Constraints (`gaussian_constraints`)
Apply Gaussian priors on any resonance mass, width, coupling, or global phase directly under a `resonances:` entry in YAML. When constrained with `(mean, sigma)`, the minimizer adds $(\theta - \mu)^2 / \sigma^2$ to total $\chi^2$.

Make sure the parameter is floated (`*_fixed: false`) so Minuit can vary it under the constraint:
```yaml
waves:
  - l: 2
    name: "D-wave"
    type: "mass_dependent"
    model: "barrier_two_breit_wigner"
    resonances:
      - name: "a2_1320"
        mass: 1.3182
        mass_fixed: false
        mass_limits: [1.20, 1.45]
        width: 0.107
        width_fixed: false
        width_limits: [0.05, 0.20]
        gaussian_constraints:
          mass: [1.3182, 0.0006]       # [mean, sigma] in GeV
          width: {mean: 0.107, sigma: 0.005}
      - name: "a2_1700"
        mass: 1.706
        width: 0.38
        gaussian_constraints:
          mass: [1.706, 0.020]
          width: [0.380, 0.050]
```
Supported keys in `gaussian_constraints`:
- Single Breit-Wigner / Flatté: `mass` (`m`), `width` (`w`), `mass_flatte`, `mass_bw`, `width_bw`, `g_s` (`g_etapi`), `g_kk`, `g_etaprimepi`
- Two-Breit-Wigner: `mass`/`width` automatically map to `Mass1`/`Width1` (resonance index 1) or `Mass2`/`Width2` (resonance index 2), or specify `mass1`/`mass2`/`width1`/`width2` explicitly
- Any exact internal Minuit parameter name (e.g. `MD_shared_a2_1320_Mass`, `MD_shared_a2_1320_1700_Width2`, `MD_shareda_a2_1320_1700_globalphase2`, `MD_sharedb_a2_1320_1700_globalphase2`)

---

## 8. Physics Summary Reports & Diagnostic Plotting

### Formatted Physics Summary Table (`mom2amp summary`)
Inspects `<output_dir>/fit/nominal_best.root`, extracts Minuit parameters and goodness-of-fit statistics, and generates plain text and Markdown reports:
```bash
mom2amp summary configs/a2CS_SPiecewise_DBreitWigner.yaml
```
Reports include:
1. **Fit Quality Overview**: Total $\chi^2$, NDF, reduced $\chi^2 / \text{NDF}$, Minuit status, EDM, and convergence state.
2. **Resonance Parameters**: Mass $M$ and width $\Gamma$ (in GeV) with Minuit error, initial value, limits, and Free/Fixed status.
3. **Couplings & Piecewise Amplitudes**: Coupling constants $k$ and per-mass-bin piecewise magnitudes/phases.
4. **Exported Reports**: `<output_dir>/reports/fit_summary.txt` and `<output_dir>/reports/fit_summary.md`.

### Diagnostic Plots & Moment Comparison (`mom2amp plot`)
Evaluates the nominal best fit, randomized starts in `<output_dir>/fit/starts/`, and experimental MCMC moments:
```bash
mom2amp plot configs/a2CS_SPiecewise_DBreitWigner.yaml
```
Common options:
- `--n-lowest-chi2 <N>`: Overlay the top $N$ lowest $\chi^2$ fit curves (Rank 1 solid red, ranks 2..N semi-transparent red).
- `--moments <filter>`: Filter moments (`"all"`, `"L=2"`, `"L=4"`, or `"H_0_0_0,H_0_2_0"`).
- `--unnormalized-moments-file <path>`: Explicit `UnnormalizedMoments_vs_Mass.root` override.
- `--formats <png,pdf>`: Output formats (default: `png,pdf`).
- `--reference-amplitude <name>`: Reference/anchor amplitude for relative phase plotting (e.g. `a_2_1`, `a_2_2`).

Generated Figures:
1. **Multi-Start $\chi^2$ Landscape**: `<output_dir>/plots/multistart_chi2_landscape.{png,pdf}` (and `multistart_chi2_landscape_all_tbins.{png,pdf}` with `--chi2-landscape`) highlighting starts within `plateau_delta_chi2` of the global minimum.
2. **Individual & Overview Moment Comparisons**: `<output_dir>/plots/moments/{moment}.{png,pdf}` and `moments_overview.{png,pdf}`.
3. **Fitted Amplitude Intensities, Phases & Components**: `amplitudes_magnitude_vs_mass.{png,pdf}`, `amplitudes_intensity_vs_mass.{png,pdf}`, `amplitudes_phase_vs_mass.{png,pdf}`, and per-wave panels under `plots/amplitudes/individual/` (`<wave>_{magnitude,squared,intensity_and_phase,phase,components}.{png,pdf}`).
4. **Grouped Wave Overviews**: `plots/amplitudes/overview_{D_waves_positive,D_waves_negative,S_waves,all_waves}.{png,pdf}` and `amplitudes_overview_vs_mass.{png,pdf}` with shared y-axes and aligned phase panels.
5. **Multi-$t$ Resonance Parameters, Component Decompositions & $S,P,D$ Intensities** *(under `<base_dir>/plots/amplitudes_vs_t/`)*:
   - `spd_waves_refl_separated_vs_mass_all_tbins.{png,pdf}`: Natural ($\epsilon = +1$) vs unnatural ($\epsilon = -1$) parity mass spectra overlaid with $H_0(0,0)$ data and Total $\sum |V|^2$.
   - `spd_waves_refl_separated_vs_t.{png,pdf}` and `spd_waves_total_reflectivity_vs_t.{png,pdf}`: Integrated reflectivity-separated and total $S,P,D$ yields vs $-t$.
   - `spd_waves_vs_mass_all_tbins.{png,pdf}`: Total-reflectivity $S,P,D$ mass spectra across all $-t$ bins.
   - `individual/<wave>_components_vs_t.{png,pdf}`, `<L>_wave_components_vs_t.{png,pdf}` / `<L>_waves_components_vs_t.{png,pdf}`, and `<L>_waves_components_refl_separated_vs_t.{png,pdf}`: Component decompositions (individual resonances, conformal polynomial continuum, interference terms, and total intensity) with top-mounted legends and reflectivity-separated rows.
   - `resonance_parameters_vs_t.{png,pdf}`, `resonance_<name>_params_vs_t.{png,pdf}`, and `parameters_vs_t/<param>_vs_t.{png,pdf}`.

---

## 9. Reflectivity-Separated Resonance Cross-Section Calculation

Extracts acceptance-corrected yields and differential cross section $\frac{d\sigma}{dt}$ separated by natural parity exchange ($\epsilon = +1$) and unnatural parity exchange ($\epsilon = -1$) from the fitted mass-dependent resonance parameters.

### Mathematical Formalism
1. **Acceptance-Corrected Resonance Yield per Wave**:
   $$Y_w = \frac{1}{\Delta m} \int_{m_{\text{min}}}^{m_{\text{max}}} |A_w(m)|^2 \, dm, \quad A_w(m) = \sqrt{\rho_{\text{system}}(m)}^p \, k_w \, \frac{N_0 \, B_L(q,R)/B_L(q_0,R)}{M^2 - m^2 - i M \Gamma(m)}$$
   where $p \in \{0, 1\}$ (`has_kinematic`), $N_0 = M\Gamma_0$ when `peak_normalized` (else $1$), and $B_L$ / dynamic $\Gamma_L(m)$ apply when `has_barrier` is active (reducing to standard Breit-Wigner when disabled). Minuit uncertainty propagates linearly as $\sigma(Y_w) = 2 \frac{Y_w}{|k_w|} \sigma(k_w)$ (while MCMC propagation evaluates the full non-linear integral per posterior sample).
2. **Reflectivity Sums**:
   $$Y^{(\pm)} = \sum_{w \in \text{Pos/NegRefl}} Y_w, \quad Y^{(\text{tot})} = Y^{(+)} + Y^{(-)}$$
3. **Differential Cross Section ($\mu\text{b}/\text{GeV}^2$)**:
   $$\frac{d\sigma^{(\pm, \text{tot})}}{dt} = \frac{Y^{(\pm, \text{tot})}}{\text{den\_factor} \cdot \mathcal{L} \cdot \Delta t \cdot \mathcal{B}}$$
   where $\mathcal{L}$ is integrated luminosity ($\text{pb}^{-1}$ with $\text{den\_factor} = 10^6\ \text{pb}/\mu\text{b}$), $\Delta t = t_{\max} - t_{\min}$, and $\mathcal{B}$ is the product branching ratio.
4. **Production Reflectivity Fraction**:
   $$F^{(+)} = \frac{Y^{(+)}}{Y^{(\text{tot})}} = \frac{d\sigma^{(+)}/dt}{d\sigma^{(\text{tot})}/dt}$$
5. **MCMC Posterior Uncertainty Propagation**:
   Evaluates the full non-linear integral across each posterior sample $j \in [1, N]$ from `mcmc_params`, extracting standard deviations and asymmetric 68% credible intervals (16th and 84th percentiles) that preserve full parameter and wave correlations.

### CLI Execution & Multi-$t$-bin Evaluation
```bash
# Single fit (auto-detects MCMC propagated file if present)
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020

# Explicit MCMC file or Minuit-only errors
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --mcmc-file mcmc_propagation_spiecewise_results.root
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --no-mcmc

# Multi-t-bin evaluation with Phase-1 benchmarks & theory bands
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin all
```

---

## 10. Multi-Start Execution & MCMC Error Propagation

### Motivation
Because the bilinear relations linking angular moments to partial-wave amplitudes produce a non-convex $\chi^2$ landscape with multiple local minima:
1. **Multi-Start Global Minimum Search (`mom2amp fit`)**: Launches randomized starts across CPU cores (`--n-threads`), saving isolated per-seed outputs to `<output_dir>/fit/starts/MassDependentResults_<seed>.root` and logs to `fit_seed_<seed>.log`. Finding a broad lowest-$\chi^2$ plateau within `plateau_delta_chi2` (e.g. $\Delta\chi^2 \le 0.05$) verifies global minimum discovery and writes `<output_dir>/fit/nominal_best.root`.
2. **Continuation Fits & Seed Ranges**: Sample additional seeds without rerunning completed trials:
   ```bash
   mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --seed-range 5001:10000 --skip-existing
   ```
   Post-fit analysis aggregates all completed seeds (`1..10000`) automatically.
3. **MCMC Posterior Propagation (`mom2amp propagate`)**: Initializes each sampled posterior entry in the BruFit `MCMCTree` at the central global minimum (`nominal_best_params.root`), runs isolated worker processes (`mcmc_fits/worker_*.root` avoiding `TFormula`/`RooWorkspace` contention), and merges into an output ROOT file containing:

| Tree / Object | Rows | Contents |
| :--- | :---: | :--- |
| `central_params` | 1 | Best-fit global parameters ($M, \Gamma$, couplings, polynomial coefficients) and errors |
| `central_chi2` | 1 | Best-fit total $\chi^2$, Minuit status code, validity flag |
| `central_result` | $N_{\text{bins}}$ | Nominal amplitudes ($a_{\ell,m}, b_{\ell,m}$) and moments $H(L,M)$ per mass bin |
| `mcmc_params` | $N_{\text{MCMC}}$ | Fitted global parameters for each MCMC posterior sample |
| `mcmc_chi2` | $N_{\text{MCMC}}$ | Total $\chi^2$, status, and validity flag for each MCMC sample |
| `mcmc_result` | $N_{\text{MCMC}} \times N_{\text{bins}}$ | Fitted amplitudes and moments per mass bin for each MCMC sample |
| `c_chi2_dist` | Canvas | Diagnostic sorted $\chi^2$ plateau graph and distribution histogram |

*(Superseded standalone ROOT/Bash scripts from earlier workflows remain archived under [`macros/legacy/`](../macros/legacy/).)*

---

## 11. Modular C++ Architecture & Optimization

| Component | Files | Role |
|---|---|---|
| **Chi2Engine** | [`include/MassDependentFitter.h`](../include/MassDependentFitter.h), [`src/Chi2Engine.cpp`](../src/Chi2Engine.cpp) | Pre-compiles flat parameter routing arrays, manages the contiguous $O(1)$ covariance cache, performs LU matrix inversion with singular fallback, and evaluates $\chi^2$. |
| **MassDependentFunction** | [`include/MassDependentFunction.h`](../include/MassDependentFunction.h) | Evaluates Breit-Wigner, Blatt-Weisskopf barrier BW variants, Flatté, conformal polynomial, and JIT-registered custom formulas. |
| **ParameterManager** | [`include/MassDependentFitter.h`](../include/MassDependentFitter.h), [`include/FitInternalUtils.h`](../include/FitInternalUtils.h), [`src/ParameterManager.cpp`](../src/ParameterManager.cpp) | Registers Minuit parameters, applies `WaveInitRule` strategies, handles bounds/steps, and serializes results to ROOT trees. |
| **MCMCFitter** | [`include/MassDependentFitter.h`](../include/MassDependentFitter.h), [`src/MCMCFitter.cpp`](../src/MCMCFitter.cpp) | Multi-threaded worker pool orchestrator for evaluating MCMC posterior chains and propagating uncertainties. |
| **MassDependentFitter** | [`include/MassDependentFitter.h`](../include/MassDependentFitter.h), [`src/MassDependentFitter.cpp`](../src/MassDependentFitter.cpp) | High-level coordinator interfacing with `ROOT::Math::Minimizer` (Minuit2), managing datasets, and controlling fit execution. |

### Parameter Conventions & Performance
- **Piecewise parameters**: `MI_<mass_bin>_<wave>` (e.g. `MI_1.320000_a_0_0`, `MI_1.320000_aphi_0_0`).
- **Shared resonance parameters**: `MD_shared_<resonance>_<param>` (e.g. `MD_shared_a2_1320_Mass`, `MD_shared_a2_1320_Width`).
- **Shared global phases** *(when `shared_phase` is `true` / `"l"`)*: `MD_shared{a,b}_<wave>_globalphase*` (per reflectivity) or `MD_<wave>_globalphase*` (per $L$). When `shared_phase: false` (`option == 0`), no `globalphase` parameters are created and production phases stay fixed at $0$.
- **Wave couplings**: `MD_<wave>_<resonance>_<param>` (e.g. `MD_a_2_1_a2_1320_k`).
- **Inner-loop optimizations**: Pre-compiled integer routing arrays eliminate inner-loop string/map lookups; contiguous `BinCovarianceCache` vectors allow zero-allocation $\chi^2$ evaluation; resonance parameters are pre-buffered once per Minuit step.

---

## 12. GPU-Accelerated JAX Backend (`--backend jax`)

An optional **100% GPU, zero-Minuit2** optimization and uncertainty-propagation backend built on **JAX + Optax** accelerates `independent`, `joint`, `coupled`, and `propagate` modes by orders of magnitude on NVIDIA GPUs (tested on `8 × Tesla T4`, CUDA `13.3`).

### Environment Setup
Keep the default CPU environment lightweight by installing the optional `gpu` environment defined in [`pixi.toml`](../pixi.toml):
```bash
pixi install -e gpu
pixi run -e gpu python -c "import jax; print(jax.devices())"
```

### Usage (YAML or CLI)
Add a single line to any fit YAML config:
```yaml
backend: "jax"   # "minuit2" (default CPU) or "jax" (100% GPU)
```
Then run normally:
```bash
pixi run -e gpu mom2amp fit configs/<config>.yaml
pixi run -e gpu mom2amp propagate configs/<config>.yaml
pixi run -e gpu mom2amp plot configs/<config>.yaml
```
Or override on the command line without modifying the YAML:
```bash
pixi run -e gpu mom2amp fit configs/<config>.yaml --backend jax --output-dir logs_<name>_gpu
```
Optional flags:
- `--brufit-moments FILE` (defaults to the bundled [`python/mom2amp/data/brufit_moments_L2_M2_R2.txt`](../python/mom2amp/data/brufit_moments_L2_M2_R2.txt)).
- `--jax-cache FILE` (defaults to `<output_dir>/.jax_*_cache.npz`).
- `--ref-root FILE` (optional for `joint`; otherwise the parameter registry is built directly from YAML).

All available GPUs are used automatically via `jax.pmap` across all modes (`independent`, `joint`, `coupled`, and `propagate`); pin a single GPU with `CUDA_VISIBLE_DEVICES=0`. When `backend: "jax"` is set in YAML (or `--backend jax` is passed) from the default CPU environment, `mom2amp` transparently re-execs into `.pixi/envs/gpu/bin/python`.

### Algorithm (3-Stage Mixed-Precision Pipeline)
1. **Stage 1 — Global Multi-Start (`Adam f32 → L-BFGS f64`):**
   - Evaluates the $K$-matrix/$P$-vector directly in batched `jax.numpy` and computes all 40 moments (`H_0`, `H_1`, `H_2`) via one bilinear `einsum` tensor multiply.
   - Runs `optax.adam` in `float32` (32× higher peak compute than FP64 on Turing Tesla T4, using a `float32`-safe imaginary branch-cut regulator `1e-5j`), then promotes top candidates to `optax.lbfgs` in `float64` (`1e-12j`, exact parity with C++ `Chi2Engine`).
2. **Stage 2 — Top-$K$ Diverse Per-Block Recombination:**
   - Selects up to `n_recomb_basins=5` distinct Stage 1b basins separated in shared `(Mass, g)` space (`min_shared_dist=0.25`).
   - Because each $(channel, t\text{-bin})$ block decouples for fixed shared parameters, each block is independently re-searched to escape combinatorial local traps across blocks.
3. **Stage 3 — Joint Damped Newton Polish & Exact Analytical Hesse Errors:**
   - Unfreezes all parameters and polishes with `L-BFGS f64 → Damped Newton` using the exact analytical Hessian (`jax.hessian` in `float64`).
   - Computes exact covariance errors $\sigma_i = \sqrt{2 (H^{-1})_{ii}}$, checks positive-definiteness ($\lambda_{\min}(H) > 0$), checks parameter limits, and computes exact $\text{EDM} = \frac{1}{2} g^\top H^{-1} g$.
   - Selects the lowest-$\chi^2$ strictly valid basin and reports plateau replication (`plateau_delta_chi2=0.5`).

### Modules & Verified Outputs
| Mode | Module | Output ROOT |
| :--- | :--- | :--- |
| **General YAML model** | [`python/mom2amp/jax_model.py`](../python/mom2amp/jax_model.py) | Shared K-matrix/P-vector builder (arbitrary poles, `pvec_order`, `cm`, ratios, limits, priors) |
| **Individual $t$-bin** | [`python/mom2amp/jax_tbin.py`](../python/mom2amp/jax_tbin.py) | `<run_dir>/<tbin>/fit/nominal_best.root` (YAML-driven via `jax_model.py`) |
| **GPU `propagate`** | [`python/mom2amp/jax_tbin.py`](../python/mom2amp/jax_tbin.py) | `<run_dir>/<tbin>/mcmc/mcmc_propagated.root` |
| **Joint multi-$t$-bin** | [`python/mom2amp/jax_joint.py`](../python/mom2amp/jax_joint.py) | `<run_dir>/fit/starts/JointResults_jax_best.root` (strict guard for `S2_PnoBG_D0 a0_980`) |
| **Coupled-channel** | [`python/mom2amp/jax_coupled.py`](../python/mom2amp/jax_coupled.py) | `<run_dir>/fit/starts/CoupledResults_jax_best.root` (YAML-driven via `jax_model.py`) |
| **Coupled `propagate`** | [`python/mom2amp/jax_coupled.py`](../python/mom2amp/jax_coupled.py) | `<run_dir>/<ch>/<tbin>/mcmc/mcmc_propagated.root` |

### Verified Benchmark (`Joint S2`, `338` Free Parameters)
| Method | Hardware / Budget | Total $\chi^2$ | EDM | Wall Time |
| :--- | :--- | ---: | ---: | ---: |
| **C++ Minuit2 (best of 2,056)** | CPU (125 cores) | `20235.2807` | `9.18e-07` | `10,037 s` (seed `186` alone) |
| **Pure gradient-free DE (`f32`)** | `1 × T4`, `409,600` evals | `195566.40` | — | `4.04 s` (stalls in 338D) |
| **JAX autodiff (`8,192` cold starts)** | `8 × T4`, Stage 1 only | `20244.95` | — | `218 s` (`3.6 min`) |
| **JAX full 3-stage (zero Minuit2)** | `8 × T4`, Stage 1+2+3 | **`20079.5986`** | **`6.87e-22`** | `~4.5 min` |

- **Exact `float64` GPU parity vs. C++ `Chi2Engine`** (`JointResults_186.root`): `diff = -8.98e-09` (`< 5e-13` relative error).
- **Verified individual $t$-bin parity vs. CPU Minuit2 (`AllWaves_KMatrixPVector_S2_PnoBG_D0`, 5 $t$-bins, all `isValid=True`):**
  `t010020` (`5418.2628`, `Δ=-1.2e-6`), `t020032` (`2953.2150`, `Δ=-3.0e-5`), `t032050` (`4260.0086`, `Δ=-9.7e-6`), `t050075` (`3372.5962`, `Δ=-1.2e-6`), `t075100` (`3943.6443`, `Δ=-1.3e-6`).
- **Verified coupled-channel cold-start GPU fit ($\eta\pi^0 + \eta'\pi^0$, `403` free params):** `total_chi2 = 20660.9431` (`moments = 20456.2614`, `penalty = 204.6817`, `EDM = 1.425e-21`, `is_valid = 1`, `at_limit = 0`).
- **Forward-only throughput (`1 × T4`):** `223,512` full 5-$t$-bin evals/s (`~1.12M` $t$-bin evals/s) in `float32`; `26,302` evals/s in `float64`.
- **Scientific benefit:** At this speed, coupled-channel ($\eta\pi^0 + \eta'\pi^0$) fits can be **cold-started directly on GPU**, eliminating initialization bias from single-channel joint fits.
- **Note on plotting:** [`plotter.py`](../python/mom2amp/plotter.py) remains CPU-bound (Matplotlib/`mplhep`) and reads all exported GPU ROOT files seamlessly via `mom2amp plot`.
- **Note on `propagate` burn-in:** `mcmc_propagation.burn_in_percent` defaults to `10.0` (dynamically dropping the first 10% of `MCMCTree` entries when `burn_in <= 0` in both GPU JAX propagators and `src/MCMCFitter.cpp`) to exclude un-thermalized initial BruFit MCMC samples. Set `burn_in_percent` (or explicit `burn_in: <N>`) in YAML to override.
- **Note on general YAML parity (`jax_model.py`, `float64` `t010020`):** `S2 a0_980` (`74` free, `diff=-8.94e-10`), `S2 a0_980+a0_1450` (`78` free, `diff=+2.32e-10`), `S1 a0_980+a0_1450` (`74` free, `diff=-6.01e-10`), `DirectBG a0_980+a0_1450` (`122` free, `diff=-1.02e-9`), and coupled-channel `S2_PnoBG_D0` (`diff=-3.64e-12`).
