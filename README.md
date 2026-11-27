# Moments2Amplitudes

[![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/nseptian/Moments2Amplitudes)

An end-to-end **moment analysis and mass-dependent partial-wave amplitude modelling framework** uniting acceptance-corrected **moment estimation (`momentfit`)** with **amplitude fitting from moments (`mom2amp`)**.

The repository provides a complete workflow going from experimental event trees and phase-space Monte Carlo to acceptance-corrected angular moments, underlying partial-wave amplitudes, resonance parameters, and cross sections (with included examples configured for polarized meson photoproduction, such as $\gamma p \to \eta\pi^0 p$):

1. **Moment Estimation (`momentfit`)** — Computes acceptance-corrected moments $H_\alpha(L, M)$ via the **linear algebra method** (`Moments`), regularizes the statistical covariance matrices to guarantee positive-definiteness, and executes **BruFit Markov Chain Monte Carlo (MCMC)** fits (`BruMcmcFixedCovariance` / `BruMcmcCovariance`) with live monitoring, Effective Sample Size (ESS) diagnostics, targeted single-bin retries, and intensity-weighted acceptance calculation.
2. **Amplitude Extraction (`mom2amp`)** — Fits mass-dependent partial-wave amplitude model $T_{J, m}^\epsilon$ (spin $J$, projection $m$, reflectivity $\epsilon = \pm 1$) globally across invariant mass using the MCMC moment values and covariance matrices via `Minuit2`, propagates posterior uncertainties across MCMC chains.

---

## End-to-End Pipeline Overview

```mermaid
flowchart LR
    subgraph P1 ["1. Moment Estimation (pixi run momentfit)"]
        D["Data & Phase-Space MC\n(ROOT Trees)"] --> LA["Linear Algebra\n(Moments + py39)"]
        LA -->|"unnorm_moments_phys.pkl"| EXP["Covariance Export & Regularization\n(ExportCovarianceC.C)"]
        EXP -->|"BruCovMatrix_*.root"| MCMC["BruFit MCMC\n(RunMomentFit.sh / MomentFit.C)"]
        MCMC -->|"Monitor / Collector / Retry\n& CalculateAcceptance"| RES["ResultsBruMcmc*.root\n(Moments & Covariance)"]
    end

    subgraph P2 ["2. Amplitude Extraction (pixi run mom2amp)"]
        RES --> FIT["Multi-Start Chi2 Fit\n(Minuit2 + MassDependentFitter)"]
        FIT --> PROP["MCMC Uncertainty Propagation\n& Physics Summary"]
        PROP --> OUT["Amplitudes, Phases,\n& Cross Sections vs t"]
    end
```

---

## Physics Background

Rather than fitting partial-wave amplitudes directly to unbinned event data, the framework separates the analysis into moment extraction followed by amplitude modeling from moments. For two-body decay angular distributions (illustrated here for polarized two-pseudoscalar photoproduction), the angular distribution is expanded in angular moments $H_\alpha(L, M)$, which are bilinear combinations of the underlying partial-wave amplitudes $T_{\ell, m}^\epsilon$:

$$H(L, M) = \sum_{\ell, m, \ell', m'} C_{\ell, m, \ell', m'}^{L, M} \, T_{\ell, m} T_{\ell', m'}^*$$

Because moment estimation and amplitude extraction sit cleanly in two coupled stages:
- **`momentfit`** combines the exact acceptance integral matrix from the linear algebra method (`Moments`) with BruFit MCMC sampling.
- **`mom2amp`** enforces mass-dependent parameterizations across all mass bins simultaneously against the full moment covariance matrix, runs multi-start randomized minimization to establish global minima, and propagates experimental errors from posterior MCMC chains.

---

## Prerequisites & Setup

### Prerequisites
- **[Pixi](https://pixi.sh/)** — manages both the primary Python 3.12 runtime (`default`) and the isolated Python 3.9 + ROOT 6.28 environment (`py39`) used by Stage 1 linear algebra.
- **[CERN ROOT](https://root.cern/)** (v6.36+ LTS recommended) — built with C++17, `Minuit2`, `RooFit`, `MathMore`, `PyROOT` (matching Python 3.12), and ACLiC enabled.
- **[BruFit](https://github.com/dglazier/brufit)** — compiled against the ROOT 6.36 installation above.
- **[Moments](https://github.com/bgrube/Moments)** *(required for Stage 1 `momentfit` linear algebra)* — used inside the Pixi `py39` environment.

### Environment Setup

1. **Clone and install Pixi environments:**
   ```bash
   git clone https://github.com/nseptian/Moments2Amplitudes.git
   cd Moments2Amplitudes

   # Primary environment (Python 3.12 for mom2amp & BruFit MCMC)
   pixi install

   # Optional: Python 3.9 + ROOT 6.28 environment for Stage 1 linear algebra (Moments)
   pixi install -e py39
   ```

2. **Configure local ROOT and BruFit paths via `.env`:**
   ```bash
   cp .env.example .env
   ```
   Edit `.env` to point `BRUFIT` and `ROOTSYS` (if using a system/custom ROOT 6.36 build) to your local installations. Alternatively, export them in your shell or source [`set_env.sh`](set_env.sh):
   ```bash
   source set_env.sh
   ```

3. **Precompile the C++ fitting libraries (optional; auto-compiled on demand):**
   ```bash
   pixi run mom2amp compile --force
   ```

---

## Workflow Part 1: Moment Estimation (`momentfit`)

The `momentfit` pipeline is configured through a declarative YAML file (e.g., [`configs/momentfit_nominal.yaml`](configs/momentfit_nominal.yaml)) and executes four coordinated stages across $t$-bins and $L_{\max}$ multipoles:

```bash
# Validate paths and configuration, or preview commands without executing
pixi run momentfit configs/momentfit_nominal.yaml --validate
pixi run momentfit configs/momentfit_nominal.yaml --dry-run --tbin t010020 --max-l 4

# Run the full pipeline (1: linear algebra -> 2: SPD covariance -> 3: BruFit MCMC -> 4: plot)
pixi run momentfit configs/momentfit_nominal.yaml

# Run individual stages
pixi run momentfit configs/momentfit_nominal.yaml --stage 1 --tbin t010020 --max-l 4
pixi run momentfit configs/momentfit_nominal.yaml --stage 2 --tbin t010020 --max-l 4
pixi run momentfit configs/momentfit_nominal.yaml --stage 3 --tbin t010020 --max-l 4

# Monitor live progress, inspect diagnostics, and run targeted retries for low-ESS bins
pixi run momentfit configs/momentfit_nominal.yaml --monitor --watch
pixi run momentfit configs/momentfit_nominal.yaml --collect --max-l 8
pixi run momentfit configs/momentfit_nominal.yaml --retry --max-l 8 --max-retries 2

# Visualize regularized vs. raw proposal covariance matrices and calculate acceptance
pixi run momentfit configs/momentfit_nominal.yaml --plot-cov -t t010020 -l 8
pixi run momentfit configs/momentfit_nominal.yaml --calculate-acceptance --max-l 4

# Compare unnormalized moments from Linear Algebra vs. BruFit MCMC
pixi run momentfit configs/momentfit_nominal.yaml --plot --plot-type overlay
```

You can also invoke the standalone launcher `./run_momentfit.py --config configs/momentfit_nominal.yaml` or run Stage 3 directly via `bash macros/RunMomentFit.sh --config configs/momentfit_nominal.yaml`.

See **[`docs/MOMENTFIT.md`](docs/MOMENTFIT.md)** for full stage details, SPD regularization parameters, ESS convergence criteria, binner recovery, and CLI options.

---

## Workflow Part 2: Amplitude Extraction (`mom2amp`)

Once `ResultsBruMcmcFixedCovariance.root` (or `ResultsBruMcmcCovariance.root`) files are available, configure waves, resonances, priors, and $t$-bins in YAML (see [`configs/`](configs/)) and run via `pixi run mom2amp`:

```bash
# 1. Validate a fit configuration
pixi run mom2amp validate configs/d_breit_wigner.yaml

# 2. Run multi-start global chi2 minimization (single t-bin or all t-bins in parallel)
pixi run mom2amp fit configs/d_breit_wigner.yaml
pixi run mom2amp fit configs/a2CS_D_BreitWigner.yaml --tbins all --tbin-workers 3

# 3. Print formatted physics parameter tables and export summary reports
pixi run mom2amp summary configs/d_breit_wigner.yaml

# 4. Generate chi2 landscape, amplitude, phase, and moment-overlay plots
pixi run mom2amp plot configs/d_breit_wigner.yaml
pixi run mom2amp plot configs/s_piecewise_d_bw.yaml --n-lowest-chi2 10 --moments L=2

# 5. Propagate BruFit MCMC posterior uncertainties across posterior chains
pixi run mom2amp propagate configs/s_piecewise_d_bw.yaml --plot

# 6. Calculate reflectivity-separated resonance cross sections across t-bins
pixi run mom2amp cs configs/a2CS_SPD_Kinematic_Barrier.yaml --tbins all

# Or run multi-start fit + MCMC propagation in one command
pixi run mom2amp run configs/s_piecewise_d_bw.yaml --propagate
```

### Documentation Guides
- **[`docs/MOMENTFIT.md`](docs/MOMENTFIT.md)** — Linear algebra (`Moments`), SPD covariance export, BruFit MCMC runner, monitor, collector, and retry workflow.
- **[`docs/MOM2AMP.md`](docs/MOM2AMP.md)** — Complete `mom2amp` guide: YAML schema, two-stage amplitude fits, model formulas, MCMC error propagation, plotting, cross sections, and C++ architecture.
- **[`docs/moments2amplitudes_technical_manual.pdf`](docs/moments2amplitudes_technical_manual.pdf)** — Mathematical derivations and technical reference ([LaTeX source](docs/moments2amplitudes_technical_manual.tex)).

---

## Python API & Running Tests

### Programmatic Analysis (`moments2amplitudes` & `BruFitResults`)
For notebooks or custom scripts inspecting MCMC moment chains or running YAML-configured amplitude fits:

```python
# 1. Inspect MomentFit BruFit MCMC results & ESS diagnostics (`uproot`-backed)
from BruFitResults import MomentsMCMC

mcmc = MomentsMCMC(fit_result_dir="run/MomentFit_.../t010020", burn_in=2000)
status = mcmc.summary()  # prints fit convergence, acceptance, tau_int, and ESS table
h000_mean, h000_err = mcmc.get_unnormalized_moments_stats(fit_bin_index=0, var_name="H_0_0_0")

# 2. Load YAML configs, inspect amplitude fits, plot, and compute cross sections
from moments2amplitudes import load_config, get_run_directory
from moments2amplitudes.summary import FitSummary
from moments2amplitudes.plotter import run_all_diagnostics_and_plots
from moments2amplitudes.cross_section import calculate_resonance_cross_section
from moments2amplitudes.momentfit import run_momentfit

# run_momentfit("configs/momentfit_nominal.yaml", stages=["collect"], max_l_filter=[4])
cfg = load_config("configs/s_piecewise_d_bw.yaml")
rundir = get_run_directory(cfg)

summary = FitSummary(cfg, rundir)
summary.load_from_root(rundir.nominal_best_root)
print(summary.generate_ascii_table())

run_all_diagnostics_and_plots(cfg, rundir)
cs = calculate_resonance_cross_section(cfg, rundir)
```

### Tests
Run the test suite using Pixi:
```bash
PYTHONPATH=python .pixi/envs/default/bin/pytest -q tests/
```

---

## References
- [BruFit (`dglazier/brufit`)](https://github.com/dglazier/brufit) — For MCMC moments estimation
- B. Grube, [Moments (`bgrube/Moments`)](https://github.com/bgrube/Moments) — Linear algebra method for acceptance-corrected angular moments
