# Moments2Amplitudes

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DeepWiki](https://img.shields.io/badge/DeepWiki-nseptian%2FMoments2Amplitudes-blue)](https://deepwiki.com/nseptian/Moments2Amplitudes)

An end-to-end **moment analysis and mass-dependent partial-wave amplitude modelling framework** uniting acceptance-corrected **moment estimation (`momentfit`)** with **amplitude fitting from moments (`mom2amp`)**.

The repository provides a complete workflow going from experimental event trees and phase-space Monte Carlo to acceptance-corrected angular moments, underlying partial-wave amplitudes, resonance parameters, and cross sections (with included examples configured for polarized meson photoproduction, such as $\gamma p \to \eta\pi^0 p$ and $\gamma p \to \pi^0\pi^0 p$):

1. **Moment Estimation (`momentfit`)** — Estimates acceptance-corrected moments and its covariance matrices $H_\alpha(L, M)$ via the **linear algebra method** (`Moments`), regularizes the statistical covariance matrices to guarantee positive-definiteness, and executes **Linear Algebra Guided BruFit Markov Chain Monte Carlo (MCMC)** fits with live monitoring, Effective Sample Size (ESS) diagnostics, targeted single-bin retries, and intensity-weighted acceptance calculation.
2. **Amplitude Extraction (`mom2amp`)** — Fits mass-dependent partial-wave amplitude model $T_{J, m}^\epsilon$ (spin $J$, projection $m$, reflectivity $\epsilon = \pm 1$) globally across invariant mass using the MCMC moment values and covariance matrices via `Minuit2`, propagates posterior uncertainties across MCMC chains.

---

## Physics Background

Rather than fitting partial-wave amplitudes directly to unbinned event data, the framework separates the analysis into moment extraction followed by amplitude modeling from moments. For two-body decay angular distributions (illustrated here for polarized two-pseudoscalar photoproduction), the angular distribution is expanded in angular moments $H_\alpha(L, M)$, which are bilinear combinations of the underlying partial-wave amplitudes $T_{\ell, m}^\epsilon$:

$$H(L, M) = \sum_{\ell, m, \ell', m'} C_{\ell, m, \ell', m'}^{L, M} \, T_{\ell, m} T_{\ell', m'}^*$$

Because moment estimation and amplitude extraction sit cleanly in two coupled stages:
- **`momentfit`** pairs the linear algebra method (`Moments`) with **linear-algebra–guided BruFit MCMC** sampling so high-dimensional multipole fits ($L_{\max} = 4, 6, 8$) converge reliably without learning proposal correlations from scratch:
  - *Stage 1–2 (Guidance & Conditioning)*: Computes deterministic acceptance-corrected moments and statistical covariances from the acceptance integral matrix, rescales them to BruFit's $\bar{H} = 2H$ convention, and regularizes the covariance matrices to be strictly Symmetric Positive-Definite (SPD).
  - *Stage 3–4 (Exact Likelihood Sampling & Diagnostics)*: Initializes `BruMcmcFixedCovariance` at the linear-algebra moments using the SPD matrix as its correlated proposal distribution, samples the unbinned BruFit likelihood across mass bins, and verifies convergence with ESS diagnostics, targeted bin retries, and Data vs. Fit moment/angular plots.
- **`mom2amp`** enforces mass-dependent parameterizations across all mass bins simultaneously against the full moment covariance matrix, runs multi-start randomized minimization to establish global minima, and propagates experimental errors from posterior MCMC chains.

---

## Prerequisites & Setup

### Prerequisites
- **[Pixi](https://pixi.sh/)** — manages both the primary Python 3.12 runtime (`default`) and the isolated Python 3.9 + ROOT 6.28 environment (`py39`) used by Stage 1 linear algebra.
- **[CERN ROOT](https://root.cern/)** (v6.36+ LTS recommended) — built with C++17, `Minuit2`, `RooFit`, `MathMore`, `PyROOT` (matching Python 3.12), and ACLiC enabled.
- **[BruFit](https://github.com/dglazier/brufit)** — compiled against the ROOT 6.36 installation above.
- **[Moments](https://github.com/bgrube/Moments)** — linear-algebra moment computation used inside the Pixi `py39` environment for `momentfit`.

### Environment Setup

Run the official guided installer (installs Pixi if missing, sets up both Python 3.12 and `py39` environments, validates/softlinks local `ROOT 6.36`, `BruFit`, and `Moments` into `.deps/`, or guides building missing components from source, writes `.env`, compiles ACLiC, and runs `pixi run doctor`):

```bash
git clone https://github.com/nseptian/Moments2Amplitudes.git
cd Moments2Amplitudes
./install.sh
```

Once installed, global wrapper commands `mom2amp` and `momentfit` are available directly from any directory (or via `pixi run mom2amp ...` / `pixi shell`), and paths resolve in order from YAML `environment:` overrides → [`.env`](.env.example) → `.deps/{root,brufit,moments}` softlinks → shell environment.

---

## Workflow Part 1: Moment Estimation (`momentfit`)

The `momentfit` pipeline is configured through a declarative YAML file (e.g., [`configs/momentfit_nominal.yaml`](configs/momentfit_nominal.yaml)) and executes four coordinated stages across $t$-bins and $L_{\max}$ multipoles:

```bash
# Validate paths and configuration, or preview commands without executing
momentfit configs/momentfit_nominal.yaml --validate
momentfit configs/momentfit_nominal.yaml --dry-run --tbin t010020 --max-l 4

# Run the full pipeline (1: linear algebra -> 2: covariance export -> 3: BruFit MCMC -> 4: plot)
momentfit configs/momentfit_nominal.yaml

# Run individual stages
momentfit configs/momentfit_nominal.yaml --stage 1 --tbin t010020 --max-l 4
momentfit configs/momentfit_nominal.yaml --stage 2 --tbin t010020 --max-l 4
momentfit configs/momentfit_nominal.yaml --stage 3 --tbin t010020 --max-l 4

# Monitor live progress, inspect diagnostics, and run targeted retries for low-ESS bins
momentfit configs/momentfit_nominal.yaml --monitor --watch
momentfit configs/momentfit_nominal.yaml --collect --max-l 8
momentfit configs/momentfit_nominal.yaml --retry --max-l 8 --max-retries 2

# Visualize regularized vs. raw proposal covariance matrices and calculate acceptance
momentfit configs/momentfit_nominal.yaml --plot-cov -t t010020 -l 8
momentfit configs/momentfit_nominal.yaml --calculate-acceptance --max-l 4

# Compare unnormalized moments (Linear Algebra vs. BruFit MCMC) and Data vs. Fit angular distributions
momentfit configs/momentfit_nominal.yaml --plot --plot-type overlay
momentfit configs/momentfit_nominal.yaml --plot --plot-type angular
```

You can also invoke Stage 3 directly via `bash macros/RunMomentFit.sh --config configs/momentfit_nominal.yaml` or run the module directly (`python -m momentfit.cli configs/momentfit_nominal.yaml`).

See **[`docs/MOMENTFIT.md`](docs/MOMENTFIT.md)** for full stage details, covariance regularization parameters, ESS convergence criteria, binner recovery, and CLI options.

---

## Workflow Part 2: Amplitude Extraction (`mom2amp`)

Once `ResultsBruMcmcFixedCovariance.root` (or `ResultsBruMcmcCovariance.root`) files are available, configure waves, resonances, priors, and $t$-bins in YAML (see [`configs/`](configs/)). Below is the complete end-to-end `mom2amp` pipeline using [`configs/a2CS_SPiecewise_DBreitWigner.yaml`](configs/a2CS_SPiecewise_DBreitWigner.yaml) (which seeds its $D$-wave from [`configs/a2CS_D_BreitWigner.yaml`](configs/a2CS_D_BreitWigner.yaml)):

```bash
# 0. (Prerequisite for Stage 2 D-wave init) Fit pure D-wave on H4 across t-bins -> logs_a2CS_dbw/
mom2amp fit configs/a2CS_D_BreitWigner.yaml

# 1. Validate the Stage 2 fit configuration
mom2amp validate configs/a2CS_SPiecewise_DBreitWigner.yaml

# 2. Run multi-start global chi2 minimization (configured t-bins or single --tbin)
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin t010020 --n-threads 20

# 3. Print formatted physics parameter tables and export summary reports
mom2amp summary configs/a2CS_SPiecewise_DBreitWigner.yaml

# 4. Generate chi2 landscape, amplitude, phase, and moment-overlay plots
mom2amp plot configs/a2CS_SPiecewise_DBreitWigner.yaml
mom2amp plot configs/a2CS_SPiecewise_DBreitWigner.yaml --n-lowest-chi2 10 --moments L=2

# 5. Propagate BruFit MCMC posterior uncertainties across posterior chains
mom2amp propagate configs/a2CS_SPiecewise_DBreitWigner.yaml --plot

# 6. Calculate reflectivity-separated resonance cross sections across t-bins
mom2amp cs configs/a2CS_SPiecewise_DBreitWigner.yaml --tbin all

# Or run multi-start fit + MCMC propagation in one command
mom2amp fit configs/a2CS_SPiecewise_DBreitWigner.yaml --propagate

# Optional 100% GPU JAX backend (independent, joint, coupled, and propagate)
pixi install -e gpu
pixi run -e gpu mom2amp fit configs/<config>.yaml --backend jax
pixi run -e gpu mom2amp propagate configs/<config>.yaml --backend jax
```

*(You can also set `backend: "jax"` directly in YAML — see Section 12 of [`docs/MOM2AMP.md`](docs/MOM2AMP.md) for setup, multi-GPU usage, and benchmarks.)*

### Documentation Guides
- **[`docs/MOMENTFIT.md`](docs/MOMENTFIT.md)** — Linear algebra (`Moments`), positive-definite covariance export, BruFit MCMC runner, monitor, collector, and retry workflow.
- **[`docs/MOM2AMP.md`](docs/MOM2AMP.md)** — Complete `mom2amp` guide: YAML schema, two-stage amplitude fits, model formulas, MCMC error propagation, plotting, cross sections, and C++ architecture.

---

## Python API & Running Tests

### Programmatic Analysis (`mom2amp` & `momentfit`)
With the editable Pixi environment active (`pixi shell` or `pixi run python ...`), both `momentfit` and `mom2amp` are directly importable for notebooks and custom analysis scripts:

```python
# 1. Inspect MomentFit BruFit MCMC chains, ESS diagnostics, and moments vs. mass
from momentfit import MomentsMCMC

mcmc = MomentsMCMC(fit_result_dir="run/MomentFit_.../t010020", burn_in=2000)
status = mcmc.summary()  # prints fit convergence, acceptance, tau_int, and ESS table
masses, h000, h000_err = mcmc.get_unnormalized_moments_vs_mass("H_0_0_0")

# 2. Run YAML-configured momentfit / mom2amp workflows, summaries, plots & cross sections
from mom2amp import load_config, get_run_directory
from mom2amp.summary import FitSummary
from mom2amp.plotter import run_all_diagnostics_and_plots
from mom2amp.cross_section import calculate_resonance_cross_section
from momentfit import run_momentfit

# run_momentfit("configs/momentfit_nominal.yaml", stages=["collect"], max_l_filter=[4])
cfg = load_config("configs/a2CS_SPiecewise_DBreitWigner.yaml")
cfg.dataset.t_bin = cfg.dataset.get_t_bins()[0]
rundir = get_run_directory(cfg)

summary = FitSummary(cfg, rundir)
summary.load_from_root(rundir.nominal_best_root)
print(summary.generate_ascii_table())

run_all_diagnostics_and_plots(cfg, rundir)
cs = calculate_resonance_cross_section(cfg, rundir)
```

### Tests
Run the unit and integration test suite via Pixi:
```bash
pixi run test
# Equivalent without activating Pixi tasks:
# PYTHONPATH=python .pixi/envs/default/bin/pytest -q tests/
```

---

## References
- D. Glazier, [BruFit (`dglazier/brufit`)](https://github.com/dglazier/brufit) — For MCMC moments estimation
- B. Grube, [Moments (`bgrube/Moments`)](https://github.com/bgrube/Moments) — Linear algebra method for acceptance-corrected angular moments

---

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
