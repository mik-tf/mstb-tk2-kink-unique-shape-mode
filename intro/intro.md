---
title: "Why a Coupled Kink Always Keeps One Sector B Internal Mode"
description: "An accessible introduction to an exact theorem proving that across every coupling sigma in (0, 1), the two-component MSTB kink TK2 supports a unique, simple, strictly positive discrete Sector B shape mode below its radiation threshold."
author: "Michaël Perreault"
date: "2026-12-29"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "One Sector B mode of the MSTB kink"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A topological kink in a one-dimensional field theory behaves like a localized particle, and when two coupled fields interact, the kink can trap a localized oscillation called a shape mode inside its core. Because shape modes store energy during kink-antikink collisions and trigger resonant bounce windows, knowing how many bound shape modes exist is central to soliton dynamics. In the classic Montonen-Sarker-Trullinger-Bishop (MSTB) model with coupling $\sigma$ between $0$ and $1$, numerical studies observed a breathing-like shape mode around the two-component kink $\mathrm{TK2}$, yet it remained unproved across all couplings whether that mode always survives at tiny $\sigma$ or whether extra modes ever peel off from the continuum at larger $\sigma$. Here we explain a fully analytic proof establishing that for every $\sigma \in (0, 1)$, the parity-preserving Sector B spectrum of $\mathrm{TK2}$ contains one and only one simple, strictly positive discrete shape mode below the radiation threshold $\sigma^2$.

**Keywords.** MSTB model, two-component kink, Sector B shape mode, Pöschl-Teller potential, Schur complement, Lean 4.

*Version 1.0.1, 2026-12-29. DOI: [10.5281/zenodo.25798681](https://doi.org/10.5281/zenodo.25798681). Companion introduction to the research paper. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Kinks with two fields and why internal modes matter {#sec.intro}

Solitary waves known as kinks appear across condensed matter, optics, and field theory whenever a field transitions smoothly from one vacuum state to another [Mon76, STB76]. A single scalar kink can always slide freely without costing energy (a zero-frequency translation mode), and in the $\phi^4$ theory it also traps one localized shape mode whose oscillation frequency $\omega = \sqrt{E}$ sits below the radiation threshold. When a second field $\chi$ is coupled to $\phi$ in the MSTB potential $V(\phi, \chi) = \frac{1}{2}(\phi^2 + \chi^2 - 1)^2 + \frac{\sigma^2}{2}\chi^2$, the lowest-energy kink for $\sigma \in (0, 1)$ is the two-component $\mathrm{TK2}$ profile $\phi_0(x) = \tanh(\sigma x)$, $\chi_0(x) = \sqrt{1 - \sigma^2}\,\mathrm{sech}(\sigma x)$ [STB76, AI19].

Small vibrations around $\mathrm{TK2}$ split by reflection symmetry into two orthogonal sectors: Sector A ($\delta\phi$ even, $\delta\chi$ odd), which carries the translation zero mode, and Sector B ($\delta\phi$ odd, $\delta\chi$ even), which describes internal oscillations of the kink's width and secondary core amplitude. Here $E = \omega^2$ denotes the squared oscillation frequency (eigenvalue of the linearized Hessian), while $\omega = \sqrt{E}$ is the mode frequency. By motivation from two-component kink-antikink scattering studies (where shape modes in related parameter regimes $\sigma \ge 1$ store kinetic energy and drive bounce resonances [AI18, AMNQ23, AMN25]), classifying the discrete Sector B spectrum of $\mathrm{TK2}$ across $\sigma \in (0, 1)$ provides the linear spectral foundation for the two-component kink sector.

![Two-component kink profile and unique discrete Sector B shape mode of the MSTB model. Panel (a) shows the $\mathrm{TK2}$ background fields $\phi_0$ and $\chi_0$ at $\sigma = 0.70$ together with the Sector B shape mode components $u_1(y)$ (odd) and $v_1(y)$ (even). Panel (b) plots the unique Sector B bound-state squared frequency $E_1(\sigma) = \omega_1(\sigma)^2$ across all $\sigma \in (0, 1)$, remaining strictly positive and strictly below the continuous radiation threshold $\sigma^2$.](figures/fig1_tk2_shape_mode_overview.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows the hyperbolic tangent kink phi_0, the bell-shaped sech kink chi_0, and the localized odd u_1 and even v_1 Sector B shape mode eigenfunctions centered at y=0 for sigma=0.70. Panel (b) shows the squared frequency E_1(sigma) lying inside the shaded region between 0 and sigma^2 for every coupling sigma in (0, 1), separated from the continuous radiation band above sigma^2.
-->

The overview in Figure 1 highlights both the spatial parity structure of the Sector B mode at intermediate coupling and its persistence across the entire open coupling interval.

# Three exact bridges across every coupling {#sec.proof}

Proving a spectral theorem for every $\sigma \in (0, 1)$ at once is harder than sampling a grid of couplings, because near $\sigma \to 0$ the binding gap $\sigma^2 - E_1(\sigma)$ is conjectured to be asymptotic to $\sigma^6 / 9$ (reaching $1.14 \times 10^{-7}$ at $\sigma = 0.10$) and the eigenfunction spreads out over hundreds of core widths. Note that $E_1(\sigma)$ is the eigenvalue (squared frequency $\omega_1^2$), so the mode frequency is $\omega_1 = \sqrt{E_1}$. Our analytic proof bypasses numerical grids completely using three elementary arguments:

1. **A variational ceiling that forces a bound state.** Testing the threshold operator $H_B / \sigma^2 - I$ on a compactly supported cutoff of an explicit polynomial-hyperbolic trial pair $(u, v)$ yields, in the large-cutoff limit, the exact rational value $q(p) = -p(17p^2 + p + 70)/105$ with $p = \sigma^2$. Since every coefficient is positive, $q(p) < 0$ for every $p \in (0, 1)$, so choosing a sufficiently large finite cutoff gives a strictly negative quadratic form and guarantees at least one discrete Sector B mode below $\sigma^2$.
2. **Exact factorizations that forbid zero or negative modes.** Rewriting the unshifted energy quadratic form splits it into two classical Pöschl-Teller nonnegative pieces plus the squared coupling $(t u + a s v)^2$, whose joint nullspace is trivial whenever $a = \sqrt{1 - p} > 0$, forcing $E_1(\sigma) > 0$.
3. **A Schur complement that prevents a second mode.** Bounding the odd component $u$ below by $-\partial_y^2 + 3 - 6\,\mathrm{sech}^2 y \ge 2$ and completing the square in $u$ reduces the even component $v$ to an effective potential strictly above $-4\,\mathrm{sech}^2 y > -6\,\mathrm{sech}^2 y$. A one-step Darboux ladder transformation shows that $-\partial_y^2 - 6\,\mathrm{sech}^2 y$ has exactly one negative even eigenvalue, leaving room for at most one Sector B bound mode below $\sigma^2$.

Together, these three analytic arguments classify the entire Sector B discrete spectrum across every coupling without parameter grids.

# Symbolic, Lean 4, and 40-digit checks {#sec.checks}

Selected algebraic and differential identities are verified symbolically in SymPy with 6/6 single-target sabotage rejections (`code/verify_mstb_tk2.py`), the ordered-field variational bounds, integer polynomial moments, and planar codimension-$1$ counting skeleton are formalized with zero `sorry` in Lean 4.36.0 (`lean/`, where Section 4.2 of the companion research paper details the integer polynomial-ring formulation of the cleared Schur identity, external integral interpretation of polynomial moments, and the paper-proved Sobolev density, Weyl compactness, and min-max bridges), and sample eigenvalues $E_1(\sigma)$ are benchmarked to $40$ significant digits via backward Taylor-Plücker ODE integration across $\sigma \in [0.10, 0.95]$.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Alberto Alonso-Izquierdo, Juan Mateos Guilarte, and Luis Miguel Nieto, whose investigations of MSTB kink manifolds and internal modes in [AIM98, AI19, AMNQ23] led us to the universal Sector B shape-mode classification on which the paper is built. The full bibliography is given in the companion research paper.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# References {#sec.references .unnumbered}

**[AI18]** A. Alonso-Izquierdo, *Reflection, transmutation, annihilation, and resonance in two-component kink collisions*, Phys. Rev. D **97** (2018), 045016, doi:10.1103/physrevd.97.045016.

**[AI19]** A. Alonso Izquierdo, *Kink dynamics in the MSTB model*, Phys. Scr. **94** (2019), 085302, doi:10.1088/1402-4896/ab1184.

**[AIM98]** A. Alonso Izquierdo, M. A. González León, and J. Mateos Guilarte, *Kink manifolds in (1+1)-dimensional scalar field theory*, J. Phys. A: Math. Gen. **31** (1998), 209-229, doi:10.1088/0305-4470/31/1/021.

**[AMN25]** A. Alonso-Izquierdo, D. Miguélez-Caballero, and L. M. Nieto, *Scattering between orthogonally wobbling kinks*, Physica D **471** (2025), 134438, doi:10.1016/j.physd.2024.134438.

**[AMNQ23]** A. Alonso-Izquierdo, D. Miguélez-Caballero, L. M. Nieto, and J. Queiroga-Nunes, *Wobbling kinks in a two-component scalar field theory: Interaction between shape modes*, Physica D **443** (2023), 133590, doi:10.1016/j.physd.2022.133590.

**[Mon76]** C. Montonen, *On solitons with an Abelian charge in scalar field theories*, Nucl. Phys. B **112** (1976), 349-357, doi:10.1016/0550-3213(76)90537-x.

**[STB76]** S. Sarker, S. E. Trullinger, and A. R. Bishop, *Solitary-wave solution for a complex one-dimensional field*, Phys. Lett. A **59** (1976), 255-258, doi:10.1016/0375-9601(76)90784-2.
