# Moments2Amplitudes TODO & Roadmap

## Symbolic Amplitude Modeling & Dynamics (`AmpForm`)

- [ ] **Evaluate `ampform.dynamics` + SymPy C++ codegen for mass-dependent lineshapes**
  - Prototype using `ampform` (`sympy.printing.cxx.cxxcode`) as a symbolic front-end in Python (`driver.py`) to compile YAML-configured lineshapes directly into C++17 evaluators for `Chi2Engine` / `MassDependentFitter` (replacing brittle regex-based translation in `translate_formula_to_cpp`), while keeping the existing BruFit `PhotoTwoSpin0Amps` / `Chi2Engine` moment-to-amplitude architecture intact.
  - Add support for unitary coupled-channel parameterizations from `ampform.dynamics`:
    - Multi-channel **K-matrix / P-vector** (e.g. coupled $\eta\pi$–$K\bar{K}$–$\eta'\pi$ or $\pi\pi$–$K\bar{K}$ S-wave and multi-pole D/P-wave fits)
    - **Chew–Mandelstam** analytic phase-space / dispersion functions
  - Export symbolic LaTeX equations from the same model AST into `fit_summary.md` / reports.

## Documentation & Technical Manual

- [ ] **Add examples** (end-to-end `momentfit` + `mom2amp` walkthroughs and figures in `docs/moments2amplitudes_technical_manual.tex`).
