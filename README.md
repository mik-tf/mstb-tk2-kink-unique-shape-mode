# Universal Existence, Simplicity, and Uniqueness of the MSTB Two-Component Kink Shape Mode

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-29.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798681.svg)](https://doi.org/10.5281/zenodo.25798681)

The analytic proof in `paper.md` (Sections 2 and 3) alone establishes that for every coupling $\sigma \in (0, 1)$ in the $1+1$D MSTB scalar field theory, the linearized Sector B Hessian around the two-component kink $\mathrm{TK2}$ has essential spectrum $[\sigma^2, \infty)$ and admits a unique, simple, strictly positive discrete shape mode $E_1(\sigma) \in (0, \sigma^2)$. Supporting artifacts (see Section 4.2 of `paper.md` for scope limits, including the `Int` polynomial-ring formulation of `schur_completion_cleared_identity` and external definite-integral interpretation of polynomial moments) provide exact SymPy algebraic/differential checks, 6/6 single-target sabotage controls, a standalone zero-sorry Lean 4.36.0 algebraic and planar codimension-1 kernel (with functional-analytic bridges proved on paper), and 40-digit Taylor-Plücker sample benchmarks.

## Contents

- `mstb-tk2-kink-unique-shape-mode.pdf` and `paper.md`: the research paper.
- `intro/`: companion plain-language introduction (`intro.md`, `intro.pdf`, and `intro/figures/`).
- `figures/`: publication figures and `figures/make_figures.py`.
- `code/`: exact SymPy algebraic/differential verification, 6/6 paired sabotage controls, and 40-digit Taylor-Plücker benchmarks (`code/verify_mstb_tk2.py`).
- `lean/`: standalone zero-sorry Lean 4.36.0 algebraic and planar codimension-1 spectral counting kernel (`lean/`).
- `results/`: archived verification logs and `results/SHA256SUMS`.
- `verify.sh`: end-to-end verification script.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On Linux with Python 3 (`sympy`, `mpmath`) and Lean 4.36.0:

```bash
bash verify.sh --fast
bash verify.sh
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
