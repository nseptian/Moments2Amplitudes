# GPU / JAX Optimization Handoff TODO (`scigrid52`)

**Worktree:** `/d/grid17/septian/Moments2Amplitudes-physical-model`  
**Branch:** `physical-model` (first commit: `7958e08`, shared NFS with `scigrid52`)  
**Shared Pixi env:** `/d/grid17/septian/Moments2Amplitudes/.pixi/envs/default/bin/python` (run with `PYTHONPATH=python` in this worktree)  
**Active config:** `configs/CoupledChannel_EtaPi0_EtaPrimePi0_S2_PnoBG_D0_a0980_pi11600_a21320_a21700.yaml`

---

## Goal
Accelerate **joint multi-$t$-bin** and **coupled-channel ($\eta\pi^0 + \eta'\pi^0$)** $K$-matrix/$P$-vector optimization by:
1. Running **GPU-batched multi-start initialization & autodiff optimization (`JAX`)** on `scigrid52` (`jax.vmap` + `jax.value_and_grad` + Adam → L-BFGS), replacing slow ~3–6h cold-start Minuit2 runs.
2. Handing the **top $K$ lowest-$\chi^2$ solutions** back to Minuit2 (`mom2amp fit`) strictly for final polishing and exact Hesse covariance errors.

---

## Status Update (Completed — 100% GPU, Zero Minuit2!)

- [x] Verified GPU hardware: **8 × Tesla T4** (`15360 MiB`, SM `7.5`, driver `610.57.04`, CUDA UMD `13.3`).
- [x] Added optional `gpu` feature/environment in `pixi.toml` (`jax[cuda13]`, `optax`, `evosax`), keeping the default CPU env untouched.
- [x] Fixed `ref_channel_index` bug in `python/mom2amp/symbolic.py` and `python/mom2amp/coupled.py` (`r_KK` now anchors to `etapi` in both channels) and added regression test in `tests/test_symbolic.py`.
- [x] Built **100% GPU, zero-Minuit2** backend across all modes (`independent`, `joint`, `coupled`, `propagate`):
  - `python/mom2amp/jax_joint.py` — Joint S2 (`float64` GPU parity vs. `JointResults_186.root`: **`diff = -8.98e-09`**, full 3-stage result: **`chi2 = 20079.5986`**, **`EDM = 6.87e-22`**, **`min_eig = 2.51e-05`**, beating best of 2,056 Minuit2 seeds by **`-155.68`** in ~4.5 min on 8 T4s).
  - `python/mom2amp/jax_coupled.py` — Coupled-channel ($\eta\pi^0 + \eta'\pi^0$, 403 free params, post-`ref_channel_index` fix). Full 8-GPU cold-start fit converged cleanly: **`total_chi2 = 20660.9431`** (`moments = 20456.2614`, `penalty = 204.6817`, **`EDM = 1.425e-21`**, `is_valid = 1`, `at_limit = 0`). Also includes multi-GPU `run_gpu_coupled_propagate` writing `<run_dir>/<ch>/<tbin>/mcmc/mcmc_propagated.root`.
  - `python/mom2amp/jax_tbin.py` — Multi-GPU (`jax.pmap`) individual $t$-bin fit + GPU MCMC `propagate` with chunked progress bars and compact Rich summary tables. All 5 individual $t$-bins matched CPU Minuit2 to **`-1.2e-6` to `-3.0e-5`** (`isValid = True`).
  - Bundled default BruFit moment equation table at `python/mom2amp/data/brufit_moments_L2_M2_R2.txt`, added `--backend jax` / YAML `backend: "jax"` to `mom2amp fit` and `mom2amp propagate`, and added auto-reexec into `.pixi/envs/gpu/bin/python`.
  - Added Rich `GPUStageProgress` bars and compact summary tables in `python/common/ui.py` matching Minuit2 UI, plus diverse top-5 multi-basin recombination and admissibility-aware winner selection.
  - `python/mom2amp/jax_model.py` — General YAML-driven K-matrix/P-vector builder (arbitrary poles, `pvec_order`, `cm=true/false`, ratios, limits, fixed flags, Gaussian priors). Wired into `jax_tbin.py` and `jax_coupled.py`; verified `float64` parity across `S2_a0980` (`-8.94e-10`), `S2_a0980_a01450` (`+2.32e-10`), `S1_a0980_a01450` (`-6.01e-10`), `DirectBG_a0980_a01450` (`-1.02e-9`), and coupled-channel (`-3.64e-12`).
  - `python/mom2amp/schema.py`, `config.py`, `src/MCMCFitter.cpp`, `jax_tbin.py`, `jax_coupled.py` — Added `mcmc_propagation.burn_in_percent: 10.0` default (dynamic 10% burn-in eliminates un-thermalized initial BruFit MCMC samples).
  - `python/common/ui.py` — Fixed-width `info` column and OS `fd 2` redirect inside `GPUStageProgress` so C++ XLA/CUDA warnings never corrupt live progress redraws while Python tracebacks remain visible.
  - Added strict `ValueError` guard to `jax_joint.py` for non-`S2_PnoBG_D0` configs.
- [ ] Optional follow-up: wire `jax_model.py` into `jax_joint.py` as well.
- [ ] Optional follow-up: compare coupled-channel moments/poles with `mom2amp plot` and rebuild `docs/moments2amplitudes_technical_notes.pdf` on a host with `pdflatex`.

---

## Step-by-Step Checklist (Original Plan)

### 1. Inspect GPU & Pin JAX Environment (`scigrid52`)
- [ ] Run `nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader` and `nvidia-smi | head -n 4` to check GPU model and CUDA version (`cuda12` vs `cuda13`).
- [ ] Add an optional `gpu` feature/environment in `pixi.toml` (keeping the default CPU env lightweight):
  - `jax[cuda12]` (or `jax[cuda13]` matching `scigrid52`), `optax`
  - Verify GPU detection: `python -c "import jax; print(jax.devices())"`
- [ ] Confirm `jax.config.update("jax_enable_x64", True)` works cleanly on the GPU (recommended for matching Minuit2 `double` precision to ~`1e-10`).

### 2. Audit Existing Model & Exact $\chi^2$ Definition
- [ ] Inspect the active config: `configs/CoupledChannel_EtaPi0_EtaPrimePi0_S2_PnoBG_D0_a0980_pi11600_a21320_a21700.yaml`
  - Note recent features already supported in `coupled.py`:
    - `fit_mode: "coupled"`
    - `init_from_joint: "logs_Joint_AllWaves_KMatrixPVector_S2_PnoBG_D0_a0980_pi11600_a21320_a21700"`
    - Per-channel `pvec_order_by_l` (e.g. `etaprimepi`: `{0: 1, 1: -1, 2: 0}`)
    - Per-channel `use_covariance` (`etapi: true`, `etaprimepi: false`)
    - Universal `MD_shared_*` (`Mass_*`, `g_*`) across all channels & $t$-bins
    - Independent `beta_*`, `re_*`/`im_*`, and `globalphase` per channel & $t$-bin
- [ ] Inspect exact moment bilinear equation coefficients used by `Chi2Engine` (`src/Chi2Engine.cpp`, `src/Equation.cpp`, `macros/ConfigureAmpsNoValues.C`) and exact acceptance-corrected data/covariance loading in `include/MomentHelper.h` (requires `ResultsCrossSection.root` — no silent `acceptance = 1.0` fallback).
- [ ] Check whether `joint.py` / `coupled.py` already have recent edits (modified Dec 26–31) before adding warm-start hooks.

### 3. Build `python/mom2amp/jax_opt.py`
- [ ] **Data loader:** Load per-block acceptance-corrected moments $\mathbf{H}_{\text{data}}^{(k)}$, inverse covariances $\mathbf{W}_k$ (full inverse with diagonal fallback when singular, or diagonal when `use_covariance: false`), and the exact Clebsch–Gordan bilinear map from the ROOT files into JAX arrays on GPU once.
- [ ] **Symbolic → JAX amplitude builder:** Reuse `mom2amp.symbolic.build_kmatrix_pvector_expr` (threshold-subtracted Chew–Mandelstam loop for $S$-wave, plain $i\rho$ for $P$/$D$-waves, asymptotically normalized Blatt–Weisskopf barriers $\bar{B}_L^2$, direct unitary $P$-vector conformal BG `re_n`/`im_n`, fixed coupling ratios `r_*`, per-pole relative phases) compiled to `jax.numpy` (`jnp`).
- [ ] **Smooth bound transforms:** Map bounded parameters via `sigmoid`/`tanh` so limits (`mass_limits`, `g_*_limits`) are never violated during Adam / L-BFGS.
- [ ] **Exact $\chi^2$ + Gaussian priors:** Sum moments $\chi^2$ across all blocks + shared Gaussian prior penalties evaluated once.
- [ ] **Numerical parity test (must pass before sweeping!):** Compare `jax_opt` $\chi^2(\boldsymbol{\theta})$ against `Chi2Engine` / `CoupledResults_*.root` (or `JointResults_*.root`) at the **exact same parameter vector** — target agreement `< 1e-6` relative error (or `< 1e-3` in absolute $\chi^2$).
- [ ] **Batched optimizer:**
  - `jax.jit` + `jax.vmap` over $B = 256\text{–}1024$ random seeds (plus optional warm-start seed from `init_from_joint`).
  - Stage 1: `optax.adam` (fast global basin search).
  - Stage 2: L-BFGS (`jax.scipy.optimize.minimize` or `optimistix`) on the top $M$ candidates.
  - Export top $K$ solutions to `jax_top_seeds.json` (with exact global parameter names matching `MD_shared_*` and `<ch>_<tbin>::MD_*`).

### 4. Wire Warm-Start Handoff into Minuit2
- [ ] Add `--init-seeds jax_top_seeds.json` (or YAML `init_from_jax:`) support to `joint.py` and `coupled.py`.
- [ ] Add **per-block dirty-parameter caching** in `JointChi2Functor` / `CCChi2Functor` (~15 lines: only re-evaluate block `i` when a parameter in `blk.localToGlobal` changed from `lastGpars`) for an immediate **~5–6×** CPU speedup during Minuit2 polishing & Hesse.
- [ ] Add 2-line `[EXIT] ret_code=...` logging in `joint.py` and `coupled.py` whenever `[JOINT][RESULT]` / `[CC][RESULT]` is missing (so any signal exit like `SIGSEGV`/`SIGABRT`/`SIGKILL` is visible immediately).

### 5. Benchmark & Verify End-to-End on `scigrid52`
- [ ] Benchmark `jax_opt.py` on `configs/CoupledChannel_EtaPi0_EtaPrimePi0_S2_PnoBG_D0_a0980_pi11600_a21320_a21700.yaml` with `256`–`1024` batched seeds on GPU; record wall time and best $\chi^2$.
- [ ] Polish the top `5`–`10` JAX seeds in Minuit2 via `mom2amp fit` and confirm:
  - Clean convergence (`VALID=1, AT_LIMIT=0, STATUS=0`)
  - Final Minuit2 $\chi^2$ matches JAX $\chi^2$ closely
  - Total wall time drops from hours to minutes
- [ ] Run `mom2amp plot` to inspect both $\eta\pi^0$ and $\eta'\pi^0$ moments, amplitudes, and pole plots (`M_bare`, `M_pole`, `Gamma_pole` vs PDG).

---

## Known Context / Gotchas
- **No silent `acceptance = 1.0` fallback:** `include/MomentHelper.h` throws if `ResultsCrossSection.root` is missing/invalid.
- **ACLiC concurrency:** Never run two `mom2amp fit` / `Compile.C` processes simultaneously on `src/` over NFS; precompile once sequentially first.
- **Threshold-subtracted CM loop:** Both `python/mom2amp/symbolic.py` and `python/mom2amp/poles.py` use the exact same threshold-subtracted $L=0$ Chew–Mandelstam loop ($\operatorname{Re}\Sigma_c(s_{\text{thr}}) = 0$, verified `|sym - pol| < 5e-16`).
- **Keep `jax_opt` strictly faithful to `pvec_order_by_l`:** The active config uses `S=2, P=-1, D=0` for `etapi` and `S=1, P=-1, D=0` for `etaprimepi`.
- **Single-channel vs. coupled-channel:** `fit_mode: "independent" | "joint" | "coupled"` dispatches cleanly through `mom2amp fit`; `export_joint.py` writes standard per-$t$-bin `nominal_best.root` files for `plot`, `propagate`, and `summary`.
- **Do not commit** unless explicitly asked.

---

## Quick Kickoff Prompt for the New Chat on `scigrid52`
> Read `docs/TODO_GPU_JAX.md` and start with Step 1: check the GPU/CUDA version with `nvidia-smi`, set up the optional `gpu` JAX environment in `pixi.toml`, and build `python/mom2amp/jax_opt.py` targeting `configs/CoupledChannel_EtaPi0_EtaPrimePi0_S2_PnoBG_D0_a0980_pi11600_a21320_a21700.yaml` with exact $\chi^2$ parity against the existing C++ engine.
