---
title: "Universal Existence, Simplicity, and Uniqueness of the MSTB Two-Component Kink Shape Mode"
description: "We prove analytically that for every coupling sigma in (0, 1) in the 1+1D MSTB scalar field theory, the linearized Sector B Hessian around the two-component kink TK2 has essential spectrum [sigma^2, infinity) and a unique, simple, strictly positive discrete shape mode E_1(sigma) in (0, sigma^2), backed by SymPy, Lean 4.36.0, and 40-digit benchmarks."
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
header_title: "Unique shape mode of the MSTB TK2 kink"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \usepackage{needspace}
  - \numberwithin{theorem}{section}\numberwithin{lemma}{section}
  - \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** In the $1+1$-dimensional Montonen-Sarker-Trullinger-Bishop (MSTB) two-component scalar field theory with potential $V(\phi, \chi) = \frac{1}{2}(\phi^2 + \chi^2 - 1)^2 + \frac{\sigma^2}{2}\chi^2$ and coupling parameter $\sigma \in (0, 1)$, the topological two-component kink $\mathrm{TK2}$ is given explicitly by $\phi_0(x) = \tanh(\sigma x)$ and $\chi_0(x) = \sqrt{1 - \sigma^2}\,\mathrm{sech}(\sigma x)$. Because the linearized $2\times 2$ Schrödinger Hessian $H$ commutes with the parity involution $(\delta\phi(x), \delta\chi(x)) \mapsto (-\delta\phi(-x), \delta\chi(-x))$, its spectrum splits orthogonally into Sector A ($\delta\phi$ even, $\delta\chi$ odd, containing the translation zero mode) and Sector B ($\delta\phi$ odd, $\delta\chi$ even). We prove unconditionally that for every coupling $\sigma \in (0, 1)$, the Sector B operator $H_B$ has essential spectrum $[\sigma^2, \infty)$ and possesses a unique, simple, strictly positive discrete eigenvalue $E_1(\sigma) \in (0, \sigma^2)$. The proof requires no parameter-box discretization and rests on three exact analytic pillars: (i) an explicit variational trial pair at threshold whose quadratic form evaluates to $q(p) = -p(17p^2 + p + 70)/105 < 0$ for all $p = \sigma^2 \in (0, 1)$; (ii) two Pöschl-Teller factorizations combined with the positive coupling term confirming $H_B > 0$; and (iii) an odd-channel Pöschl-Teller lower bound $-\partial_y^2 + 3 - 6\,\mathrm{sech}^2 y \ge 2$ together with an exact Schur-complement completion of the square bounded below by $-\partial_y^2 - 6\,\mathrm{sech}^2 y$, whose even subspace has exactly one negative eigenvalue. We complement the analytic proof with supporting SymPy algebraic and differential identity checks (with 6/6 single-target sabotage rejections), a standalone zero-sorry Lean 4.36.0 formalization of the ordered-field variational bounds, integer polynomial moments, and planar codimension-$1$ spectral counting skeleton (`leanchecker` exit 0, standard axioms only), and 40-digit Taylor-Plücker sample benchmarks across $\sigma \in [0.10, 0.95]$.

**Keywords.** MSTB model, two-component kink, shape mode, discrete spectrum, Schrödinger operator, Pöschl-Teller factorization, Schur complement, Lean 4.

**MSC 2020.** 81T10, 35Q51, 34L40, 47A75, 81Q10.

*Version 1.0.1, 2026-12-29. DOI: [10.5281/zenodo.25798681](https://doi.org/10.5281/zenodo.25798681). Research paper. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

Two-component scalar field theories in $1+1$ dimensions provide a foundational setting for studying internal vibrational modes of topological solitons, kink-antikink resonance scattering, and quantum soliton mass corrections. Introduced by Montonen [Mon76] and Sarker, Trullinger, and Bishop [STB76], the MSTB model is defined by the Lagrangian density
$$\begin{aligned}
\mathcal{L} &= \frac{1}{2}\left[(\partial_t \phi)^2 - (\partial_x \phi)^2 + (\partial_t \chi)^2 - (\partial_x \chi)^2\right] - V(\phi, \chi), \\
V(\phi, \chi) &= \frac{1}{2}(\phi^2 + \chi^2 - 1)^2 + \frac{\sigma^2}{2}\chi^2,
\end{aligned} \tag{1.1}$$
where $\sigma > 0$ is a dimensionless anisotropy parameter. For $\sigma \in (0, 1)$, the potential $V$ has two degenerate vacua at $(\phi, \chi) = (\pm 1, 0)$ and admits two distinct classes of static topological kinks connecting $(-1, 0)$ to $(+1, 0)$ [Mon76, STB76, Raj79, Ito85]: the one-component kink $\mathrm{TK1}$, given by $\phi(x) = \tanh x$ and $\chi(x) = 0$, and the two-component kink $\mathrm{TK2}$, given by
$$\phi_0(x) = \tanh(\sigma x), \qquad \chi_0(x) = a\,\mathrm{sech}(\sigma x), \qquad a := \sqrt{1 - \sigma^2} > 0. \tag{1.2}$$
Direct substitution verifies $\phi_0^2 + \chi_0^2 - 1 = -\sigma^2\,\mathrm{sech}^2(\sigma x)$, so $(\phi_0, \chi_0)$ solves the Euler-Lagrange equations $\phi_{xx} = V_\phi(\phi, \chi)$ and $\chi_{xx} = V_\chi(\phi, \chi)$ for every $\sigma \in (0, 1)$. Evaluating the classical kink energy gives $E(\mathrm{TK2}) = 2\sigma(1 - \sigma^2/3) < 4/3 = E(\mathrm{TK1})$, while the transverse ground-state eigenvalue of $\mathrm{TK1}$ is $\sigma^2 - 1 < 0$; global energetic minimality of $\mathrm{TK2}$ throughout $\sigma \in (0, 1)$ is established via energy sum rules and elliptic-coordinate Bogomolnyi bounds [STB76, Ito85, WB08, AI19], whereas $\mathrm{TK1}$ is linearly unstable in the $\chi$ channel for $\sigma < 1$ and merges with $\mathrm{TK2}$ at the bifurcation $\sigma = 1$.

Linearizing the field equations around $\mathrm{TK2}$ via $\phi(t, x) = \phi_0(x) + e^{i\omega t} \delta\phi(x)$ and $\chi(t, x) = \chi_0(x) + e^{i\omega t} \delta\chi(x)$ produces the self-adjoint $2 \times 2$ matrix Schrödinger eigenvalue problem $H \Psi = E \Psi$, where $E = \omega^2$ and
$$H = -\frac{d^2}{dx^2} I_2 + D^2 V(\phi_0(x), \chi_0(x)). \tag{1.3}$$
Because $\phi_0(-x) = -\phi_0(x)$ is odd and $\chi_0(-x) = \chi_0(x)$ is even, the diagonal potential entries $V_{\phi\phi}$ and $V_{\chi\chi}$ are even in $x$, while the off-diagonal coupling $V_{\phi\chi} = 4\phi_0\chi_0$ is odd in $x$. Consequently, $H$ commutes with the parity involution
$$(\mathcal{P}\Psi)(x) = \begin{pmatrix} -\delta\phi(-x) \\ \delta\chi(-x) \end{pmatrix}. \tag{1.4}$$
The eigenspace of $\mathcal{P}$ with eigenvalue $-1$ is Sector A ($\delta\phi$ even, $\delta\chi$ odd), which contains the translation zero mode $(\phi_0', \chi_0') = \sigma (\mathrm{sech}^2(\sigma x), -a\,\mathrm{sech}(\sigma x)\tanh(\sigma x))$ at $E = 0$. The orthogonal eigenspace of $\mathcal{P}$ with eigenvalue $+1$ is Sector B ($\delta\phi$ odd, $\delta\chi$ even), which governs parity-preserving breather-like and wobbling oscillations of the kink width and core amplitude [BC89, AIM98, AI18, AI19, AMNQ23, AMN24, AMN25, EGW25, AGMV26].

Previous investigations established the MSTB model [Mon76], the $\mathrm{TK2}$ kink and its energetic stability [STB76], special nontopological orbit solutions [Raj79], classical fluctuations and statistical mechanics [CSBT79], exact energy sum rules [Ito85], Morse-index stability counts for kinks [IT85], elliptic-coordinate Bogomolnyi minimality for Bloch-wall systems [WB08], and the full kink manifold structure [AIM98]. Normal-mode stability of two-component kinks was analyzed in [BC89], and for the MSTB $\mathrm{TK2}$ kink specifically, [AI19, Section 2 and Figure 5] derived the two continuum edges and numerically detected a discrete internal mode for sufficiently large $\sigma$. Subsequent studies investigated multi-kink collisions [AI18], longitudinal and orthogonal wobbling-kink excitations in coupled two-component models [AMNQ23, AMN24, AMN25], quantum instanton corrections to the MSTB kink mass [EGW25], and BPS/semi-BPS kink families [AGMV26]. Note that counting negative directions at zero via Morse-index theory [IT85] differs from counting discrete eigenvalues below the radiation threshold $p = \sigma^2$. A six-source literature search executed on 29 December 2026 across OpenAlex, Crossref, Zenodo, GitHub, Hexagon, and arXiv (where the live arXiv API timed out or returned HTTP 429 on four queries), supplemented by inspection of the cited literature, found numerical internal-mode curves for sufficiently large $\sigma$ [AI19] and asymptotic estimates, but no unconditional analytic proof establishing persistence at small $\sigma$, simplicity, and uniqueness of the discrete Sector B shape mode below $\sigma^2$ across every coupling $\sigma \in (0, 1)$.

```{=latex}
\begin{theorem}[Universal Sector B shape mode of $\mathrm{TK2}$]\label{thm.main}
For every coupling $\sigma \in (0, 1)$, let $H_B$ denote the restriction of the linearized MSTB Hessian (1.3) around the $\mathrm{TK2}$ kink (1.2) to the parity Sector B Hilbert space $L^2_{\mathrm{odd}}(\mathbb{R}) \oplus L^2_{\mathrm{even}}(\mathbb{R})$, with form domain $H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R})$. Then:
\begin{enumerate}[label=(\arabic*)]
\item \textbf{Essential spectrum.} $H_B$ is self-adjoint on $H^2_{\mathrm{odd}}(\mathbb{R}) \oplus H^2_{\mathrm{even}}(\mathbb{R})$ with essential spectrum $\sigma_{\mathrm{ess}}(H_B) = [\sigma^2, \infty)$.
\item \textbf{Existence and strict positivity.} $H_B$ possesses at least one discrete eigenvalue below threshold, and every eigenvalue of $H_B$ is strictly positive ($E > 0$).
\item \textbf{Simplicity and uniqueness.} The spectral projection below threshold satisfies $\dim \mathbf{1}_{(-\infty, \sigma^2)}(H_B) \le 1$. Consequently, for every $\sigma \in (0, 1)$, $H_B$ admits a unique, simple, strictly positive discrete shape mode $E_1(\sigma) \in (0, \sigma^2)$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
certificate: results/sympy_exact.txt
lean: MstbTk2.unique_simple_shape_mode_assembly
-->

Figure 1 displays the unique shape mode $E_1(\sigma)$ across the entire coupling interval $\sigma \in (0, 1)$, illustrating both its trapping strictly inside $(0, \sigma^2)$ and the dramatic narrowing of the binding gap $\sigma^2 - E_1(\sigma)$ at weak coupling $\sigma \to 0^+$.

![Universal Sector B discrete shape mode $E_1(\sigma)$ of the MSTB kink $\mathrm{TK2}$ across $\sigma \in (0, 1)$. Panel (a) shows $E_1(\sigma)$ (solid navy curve, interpolated from 46 shooting samples for $0.08 \le \sigma \le 0.98$ with endpoint limits at $\sigma = 0, 1$ appended) trapped strictly inside the discrete spectral window $(0, \sigma^2)$ below the essential-spectrum threshold $\sigma^2$ (dashed crimson curve), together with the ten 40-digit Taylor-Plücker benchmark points. Panel (b) plots the binding energy $\sigma^2 - E_1(\sigma)$ on a logarithmic scale across $0.08 \le \sigma \le 0.98$, confirming strict sub-threshold binding over seven orders of magnitude alongside the weak-coupling reference scale $\sigma^6 / 9$ (dotted).](figures/fig1_shape_mode_spectrum.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots E_1(sigma) starting at 0 at sigma = 0, rising beneath the parabolic threshold sigma^2 to a maximum near 0.456 around sigma = 0.77, and returning to 0 as sigma approaches 1, with ten circular benchmark markers lying on the curve and the essential spectrum shaded above sigma^2. Panel (b) plots the binding gap sigma^2 - E_1(sigma) on a vertical logarithmic scale from 3e-8 to 1.5 against sigma from 0.08 to 0.98, showing close agreement with the dotted sigma^6/9 reference at small sigma and smooth growth toward 1 as sigma approaches 1.
-->

The rest of this paper is organized as follows. Section \ref{sec.operator} sets up the rescaled Sector B operator $L_B = H_B / \sigma^2 - I$ and proves Theorem 1.1(1). Section \ref{sec.proof} delivers the complete analytic proof of existence, strict positivity, and codimension-$1$ uniqueness (Theorem 1.1(2) and (3)). Section \ref{sec.verification} presents the supporting SymPy checks, single-target sabotage controls, standalone Lean 4.36.0 formalization, and Taylor-Plücker benchmark table.

# Linearized Sector B Operator and Spectral Threshold {#sec.operator}

Let $p := \sigma^2 \in (0, 1)$ and $a := \sqrt{1 - p} > 0$, and introduce the rescaled spatial coordinate $y := \sigma x \in \mathbb{R}$, along with the standard hyperbolic functions
$$t := \tanh y, \qquad s := \mathrm{sech}\,y, \qquad s^2 + t^2 = 1. \tag{2.1}$$
Computing the second derivatives of $V(\phi, \chi) = \frac{1}{2}(\phi^2 + \chi^2 - 1)^2 + \frac{p}{2}\chi^2$ along the $\mathrm{TK2}$ background $(\phi_0, \chi_0) = (t, a s)$ and using $\phi_0^2 + \chi_0^2 - 1 = -p s^2$ gives
$$\begin{aligned}
V_{\phi\phi}(\phi_0, \chi_0) &= -2 p s^2 + 4 t^2, \qquad
V_{\chi\chi}(\phi_0, \chi_0) = -2 p s^2 + p + 4 a^2 s^2, \\
V_{\phi\chi}(\phi_0, \chi_0) &= 4 a s t.
\end{aligned} \tag{2.2}$$
Since $\partial_x^2 = p \partial_y^2$, dividing the eigenvalue equation $H \Psi = E \Psi$ by $p = \sigma^2$ and shifting by the threshold identity $I_2$ yields the dimensionless operator
$$L_B := \frac{1}{p} H_B - I_2 = \begin{pmatrix} -\partial_y^2 + \frac{4}{p} - 1 - \left(\frac{4}{p} + 2\right)s^2 & \frac{4 a}{p} s t \\ \frac{4 a}{p} s t & -\partial_y^2 + \left(\frac{4}{p} - 6\right)s^2 \end{pmatrix}, \tag{2.3}$$
acting on the parity Hilbert space $\mathcal{H}_B := L^2_{\mathrm{odd}}(\mathbb{R}) \oplus L^2_{\mathrm{even}}(\mathbb{R})$ with operator domain $\mathcal{D}(L_B) = H^2_{\mathrm{odd}}(\mathbb{R}) \oplus H^2_{\mathrm{even}}(\mathbb{R})$ and form domain $\mathcal{D}(Q_B) = H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R})$. Using $t^2 = 1 - s^2$ and $a^2 = 1 - p$, the diagonal potential terms combine cleanly with the off-diagonal coupling into a single nonnegative square:
$$\begin{aligned}
Q_B(u, v) &:= \langle (u, v), L_B (u, v) \rangle \\
&= \int_{-\infty}^{\infty} \left[ (u')^2 - (1 + 2 s^2) u^2 + (v')^2 - 2 s^2 v^2 + \frac{4}{p}(t u + a s v)^2 \right] dy,
\end{aligned} \tag{2.4}$$
while the unshifted rescaled energy form $\frac{1}{p}\langle (u, v), H_B (u, v) \rangle = Q_B(u, v) + \|u\|_{L^2}^2 + \|v\|_{L^2}^2$ takes the form
$$\begin{aligned}
Q_H(u, v) &:= \int_{-\infty}^{\infty} \left[ (u')^2 - 2 s^2 u^2 \right] dy + \int_{-\infty}^{\infty} \left[ (v')^2 + (1 - 2 s^2) v^2 \right] dy \\
&\quad + \frac{4}{p} \int_{-\infty}^{\infty} (t u + a s v)^2 dy.
\end{aligned} \tag{2.5}$$
Throughout, we work in the real Hilbert space $\mathcal{H}_B = L^2_{\mathrm{odd}}(\mathbb{R}) \oplus L^2_{\mathrm{even}}(\mathbb{R})$; passing to the complexification replaces squares by modulus squares and cross terms by their real parts, preserving spectral multiplicities. The quadratic forms $Q_B$ and $Q_H$ are understood on $H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R})$ by closed symmetric form extension of the operator pairings. An eigenvalue $E = \sigma^2(1 - \kappa^2)$ of $H_B$ below threshold corresponds to a negative eigenvalue $-\kappa^2 < 0$ of $L_B$, with $E \in (0, \sigma^2)$ if and only if $\kappa \in (0, 1)$.

```{=latex}
\begin{lemma}[Self-adjointness and essential spectrum]\label{lem.ess}
For every $\sigma \in (0, 1)$, $H_B$ is self-adjoint on $\mathcal{D}(H_B) = H^2_{\mathrm{odd}}(\mathbb{R}) \oplus H^2_{\mathrm{even}}(\mathbb{R})$, and $\sigma_{\mathrm{ess}}(H_B) = [\sigma^2, \infty)$ (equivalently $\sigma_{\mathrm{ess}}(L_B) = [0, \infty)$).
\end{lemma}
```

<!-- statement
id: lem-ess
label: PROVED
certificate: results/sympy_exact.txt
-->

*Proof.* Write $L_B = L_{\infty} + W(y)$, where
$$\begin{aligned}
L_{\infty} &:= \begin{pmatrix} -\partial_y^2 + \frac{4}{p} - 1 & 0 \\ 0 & -\partial_y^2 \end{pmatrix}, \\
W(y) &:= \begin{pmatrix} -\left(\frac{4}{p} + 2\right)s(y)^2 & \frac{4 a}{p} s(y) t(y) \\ \frac{4 a}{p} s(y) t(y) & \left(\frac{4}{p} - 6\right)s(y)^2 \end{pmatrix}.
\end{aligned} \tag{2.6}$$
Because $W(y)$ is a bounded symmetric matrix-valued multiplication operator decaying exponentially ($|W(y)| = O(e^{-|y|})$ as $|y| \to \infty$), $W$ is infinitesimally $L_\infty$-bounded and in fact $L_\infty$-compact (by the Rellich-Kondrachov compactness of $(-\partial_y^2 + 1)^{-1}$ multiplied by a decaying continuous weight vanishing at infinity). By the Kato-Rellich and Weyl theorems, $L_B$ is self-adjoint on $H^2_{\mathrm{odd}}(\mathbb{R}) \oplus H^2_{\mathrm{even}}(\mathbb{R})$ with $\sigma_{\mathrm{ess}}(L_B) = \sigma_{\mathrm{ess}}(L_\infty)$. By the Fourier sine and cosine transforms on $L^2_{\mathrm{odd}}(\mathbb{R})$ and $L^2_{\mathrm{even}}(\mathbb{R})$, $\sigma(-\partial_y^2) = [0, \infty)$ on both parity subspaces. Since $\frac{4}{p} - 1 > 3 > 0$ for all $p \in (0, 1)$, we obtain $\sigma_{\mathrm{ess}}(L_\infty) = [\frac{4}{p} - 1, \infty) \cup [0, \infty) = [0, \infty)$, and scaling back by $p = \sigma^2$ yields $\sigma_{\mathrm{ess}}(H_B) = [\sigma^2, \infty)$. $\square$

# Analytic Proof of Existence, Strict Positivity, and Uniqueness {#sec.proof}

We now prove Theorem 1.1(2) and (3) across all $p = \sigma^2 \in (0, 1)$ in three self-contained lemmas.

## Existence of a bound state below threshold {#sec.proof.existence}

```{=latex}
\begin{lemma}[Existence below threshold]\label{lem.existence}
For every $p = \sigma^2 \in (0, 1)$, $\inf \sigma(L_B) < 0$. Consequently, $H_B$ admits at least one discrete eigenvalue below $\sigma^2$.
\end{lemma}
```

<!-- statement
id: lem-existence
label: PROVED
certificate: results/sympy_exact.txt
lean: MstbTk2.trial_quadratic_form_neg
-->

*Proof.* Define the smooth parity-adapted functions $\tilde{u}(y) := a u_0(y)$ (odd) and $v(y)$ (even) by
$$u_0(y) := -s t + \frac{p}{2} t s (1 - 2 t^2), \qquad v(y) := t^2 + \frac{p}{2} s^2 (1 - 2 t^2). \tag{3.1}$$
Because $v(y) \to 1$ as $|y| \to \infty$, $v$ does not lie in $L^2(\mathbb{R})$, so we introduce a smooth even cutoff $\eta \in C_c^\infty(\mathbb{R})$ satisfying $\eta(r) = 1$ for $|r| \le 1$, $\eta(r) = 0$ for $|r| \ge 2$, and $0 \le \eta \le 1$. For $L > 1$, set $\eta_L(y) := \eta(y/L)$ and define the compactly supported trial pair $(u_L, v_L) := (\eta_L \tilde{u}, \eta_L v) \in H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R}) \setminus \{(0, 0)\}$.

Observe first that in the un-truncated formal integrand $\mathcal{Q}(\tilde{u}, v)$ of (2.4), the linear combination inside the $4/p$ coupling term undergoes an exact algebraic cancellation of the leading terms:
$$\begin{aligned}
t u_0 + s v &= t\left(-s t + \frac{p}{2} t s(1 - 2t^2)\right) + s\left(t^2 + \frac{p}{2} s^2(1 - 2t^2)\right) \\
&= \frac{p}{2} s (1 - 2 t^2)(t^2 + s^2) = \frac{p}{2} s (1 - 2 t^2).
\end{aligned} \tag{3.2}$$
Hence $\frac{4}{p}(t \tilde{u} + a s v)^2 = \frac{4 a^2}{p}(t u_0 + s v)^2 = p(1 - p) s^2 (1 - 2 t^2)^2$ is regular at $p = 0$ and decays like $O(e^{-2|y|})$ as $|y| \to \infty$. Likewise, $\tilde{u} = O(e^{-|y|})$, $\tilde{u}' = O(e^{-|y|})$, $v' = O(e^{-2|y|})$, and $s^2 v^2 = O(e^{-2|y|})$ all decay exponentially as $|y| \to \infty$.

Changing variables via $t = \tanh y$, $dt = s^2\,dy$, and $d/dy = s^2\,d/dt$, the formal integral $q(p) := \int_{-\infty}^\infty \mathcal{Q}(\tilde{u}, v)\,dy$ becomes a polynomial integral in $t$ over $[-1, 1]$:
$$\begin{aligned}
q(p) &= \int_{-1}^{1} \left[ (1 - p)\left(s^2 \left(\frac{du_0}{dt}\right)^2 - (1 + 2s^2)\frac{u_0^2}{s^2}\right) \right. \\
&\qquad \left. + s^2 \left(\frac{dv}{dt}\right)^2 - 2 v^2 + p(1 - p)(1 - 2 t^2)^2 \right] dt.
\end{aligned} \tag{3.3}$$
Expanding the integrand (with $s^2 = 1 - t^2$, each term is an even polynomial in $t$ of degree at most $8$; verified both in SymPy and in Lean 4, Section \ref{sec.verification.lean}) and integrating $\int_{-1}^1 t^{2k}\,dt = 2/(2k+1)$ yields identically
$$q(p) = -\frac{p(17 p^2 + p + 70)}{105}. \tag{3.4}$$
For every $p \in (0, 1)$, $p(17p^2 + p + 70) > 0$, so $q(p) < 0$.

Now compare $Q_B(u_L, v_L)$ against $q(p)$: on $|y| \le L$, $\eta_L \equiv 1$, while on $L \le |y| \le 2L$, $|\eta_L'| \le \|\eta'\|_\infty / L$ and $|v| \le 1 + p/2$, so
$$\int_{L \le |y| \le 2L} (v_L')^2\,dy \le 2 \int_{L \le |y| \le 2L} (\eta_L')^2 v^2\,dy + 2 \int_{L \le |y| \le 2L} \eta_L^2 (v')^2\,dy = O\!\left(\frac{1}{L}\right) + O(e^{-4L}), \tag{3.5}$$
and all remaining terms in $Q_B(u_L, v_L)$ outside $[-L, L]$ are $O(e^{-2L})$. Therefore $\lim_{L \to \infty} Q_B(u_L, v_L) = q(p) < 0$. Choosing a finite $L$ sufficiently large for each $p$ ensures $Q_B(u_L, v_L) < 0$ on a nonzero $H^1$ pair, yielding a genuine negative Rayleigh quotient $Q_B(u_L, v_L)/\|(u_L, v_L)\|_{L^2}^2 < 0$. By the Rayleigh-Ritz variational principle and Lemma \ref{lem.ess} ($\sigma_{\mathrm{ess}}(L_B) = [0, \infty)$), $L_B$ has at least one discrete eigenvalue below $0$, so $H_B$ has at least one discrete eigenvalue below $\sigma^2$. $\square$

## Strict positivity of the Sector B spectrum {#sec.proof.positivity}

```{=latex}
\begin{lemma}[Strict positivity]\label{lem.positivity}
For every $p = \sigma^2 \in (0, 1)$ and every nonzero $(u, v) \in H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R})$, $Q_H(u, v) > 0$. In particular, every eigenvalue $E$ of $H_B$ satisfies $E > 0$.
\end{lemma}
```

<!-- statement
id: lem-positivity
label: PROVED
certificate: results/sympy_exact.txt
lean: MstbTk2.positivity_strict
-->

*Proof.* Recall the decomposition (2.5):
$$Q_H(u, v) = Q_{\mathrm{odd}}(u) + Q_{\mathrm{even}}(v) + Q_{\mathrm{coup}}(u, v), \tag{3.6}$$
where $Q_{\mathrm{odd}}(u) := \int_{-\infty}^\infty [(u')^2 - 2 s^2 u^2]\,dy$, $Q_{\mathrm{even}}(v) := \int_{-\infty}^\infty [(v')^2 + (1 - 2 s^2) v^2]\,dy$, and $Q_{\mathrm{coup}}(u, v) := \frac{4}{p}\int_{-\infty}^\infty (t u + a s v)^2\,dy \ge 0$.

For $u \in C_{c,\mathrm{odd}}^\infty(\mathbb{R})$, $u(0) = 0$ and $t(y) = \tanh y$ has a simple zero at $y = 0$, so $w(y) := u(y)/t(y)$ lies in $C_{c,\mathrm{even}}^\infty(\mathbb{R})$. Using $t' = s^2$ and $(s^2 t)' = s^4 - 2 s^2 t^2$, direct differentiation gives the pointwise identity
$$(u')^2 - 2 s^2 u^2 - t^2 (w')^2 = (s^2 t w^2)'. \tag{3.7}$$
Integrating over $\mathbb{R}$ (with no boundary terms since $w$ is compactly supported) yields
$$Q_{\mathrm{odd}}(u) = \int_{-\infty}^\infty t(y)^2 (w'(y))^2\,dy \ge 0 \qquad \forall u \in C_{c,\mathrm{odd}}^\infty(\mathbb{R}). \tag{3.8}$$
Since $C_{c,\mathrm{odd}}^\infty(\mathbb{R})$ is dense in $H^1_{\mathrm{odd}}(\mathbb{R})$, $Q_{\mathrm{odd}}(u) \ge 0$ for all $u \in H^1_{\mathrm{odd}}(\mathbb{R})$. Moreover, if $Q_{\mathrm{odd}}(u) = 0$ for some $u \in H^1_{\mathrm{odd}}(\mathbb{R})$, choose an approximating sequence $u_n \in C_{c,\mathrm{odd}}^\infty(\mathbb{R})$ converging to $u$ in $H^1$. On every compact subinterval $K \subset (0, \infty)$, $t(u_n/t)'$ converges in $L^2(K)$ to $t(u/t)'$, and its squared $L^2(K)$ norm is bounded in the limit by $Q_{\mathrm{odd}}(u) = 0$. Thus $(u/t)' = 0$ almost everywhere on $(0, \infty)$, so $u(y) = c_+ t(y)$ on $(0, \infty)$ for some constant $c_+$. Because $t(y) \to 1$ as $y \to +\infty$ while $u \in L^2(\mathbb{R})$, we must have $c_+ = 0$, hence $u = 0$ by oddness.

Similarly, for $v \in C_{c,\mathrm{even}}^\infty(\mathbb{R})$, since $s(y) = \mathrm{sech}\,y > 0$ everywhere, $z(y) := v(y)/s(y)$ lies in $C_c^\infty(\mathbb{R})$. Using $s' = -s t$ and $s^2 + t^2 = 1$, direct differentiation gives
$$(v')^2 + (1 - 2 s^2) v^2 - s^2 (z')^2 = (-s^2 t z^2)', \tag{3.9}$$
whence integrating over $\mathbb{R}$ gives $Q_{\mathrm{even}}(v) = \int_{-\infty}^\infty (v' + t v)^2\,dy$ on $C_{c,\mathrm{even}}^\infty(\mathbb{R})$. Because $s(v/s)' = v' + t v$ is continuous from $H^1_{\mathrm{even}}(\mathbb{R})$ to $L^2(\mathbb{R})$, the identity $Q_{\mathrm{even}}(v) = \|v' + t v\|_{L^2}^2 \ge 0$ extends to all $v \in H^1_{\mathrm{even}}(\mathbb{R})$. If $Q_{\mathrm{even}}(v) = 0$ for $v \in H^1_{\mathrm{even}}(\mathbb{R})$, then $v' + t v = 0$ almost everywhere, so $v = c s$ for some constant $c \in \mathbb{R}$.

Finally, suppose $Q_H(u, v) = 0$ for some $(u, v) \in H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R})$. Because each of the three terms in (3.6) is nonnegative, all three vanish simultaneously. From $Q_{\mathrm{odd}}(u) = 0$ we get $u = 0$; from $Q_{\mathrm{even}}(v) = 0$ we get $v = c s$; and then $Q_{\mathrm{coup}}(0, c s) = \frac{4 a^2 c^2}{p} \int_{-\infty}^\infty s^4\,dy = 0$ forces $c = 0$ since $a = \sqrt{1 - p} > 0$ and $\int_{-\infty}^\infty s^4\,dy = \frac{4}{3} > 0$. Thus $(u, v) = (0, 0)$, proving $Q_H(u, v) > 0$ for every nonzero $(u, v) \in \mathcal{D}(Q_B)$. If $H_B \Psi = E \Psi$ with $\Psi \ne 0$, then $E \|\Psi\|_{L^2}^2 = p\,Q_H(\Psi) > 0$, so $E > 0$. $\square$

## Uniqueness and simplicity via Schur-complement reduction {#sec.proof.uniqueness}

```{=latex}
\begin{lemma}[Codimension-$1$ nonnegativity below threshold]\label{lem.uniqueness}
For every $p = \sigma^2 \in (0, 1)$ and every $(u, v) \in H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R})$ satisfying the single orthogonality condition $\langle v, s^2 \rangle_{L^2} = \int_{-\infty}^\infty v(y)\,\mathrm{sech}^2 y\,dy = 0$, we have $Q_B(u, v) \ge 0$. Consequently, $\dim \mathbf{1}_{(-\infty, \sigma^2)}(H_B) \le 1$.
\end{lemma}
```

<!-- statement
id: lem-uniqueness
label: PROVED
certificate: results/sympy_exact.txt
lean: MstbTk2.codimension_one_no_2d_negative_subspace
-->

*Proof.* We establish the bound in three steps.

**Step 1 (Odd-channel Pöschl-Teller lower bound).** Set $\psi_1(y) := s(y) t(y) = \mathrm{sech}\,y \tanh y$. Direct differentiation verifies $\psi_1' = s(1 - 2t^2) = s(2s^2 - 1)$ and $\psi_1'' = (1 - 6 s^2)\psi_1$, i.e., $(-\partial_y^2 + 3 - 6 s^2)\psi_1 = 2 \psi_1$. For any $u \in C_{c,\mathrm{odd}}^\infty(\mathbb{R})$, $u(0) = 0$ and $\psi_1(y) = y + O(y^3)$ vanishes simply only at $y = 0$, so $w := u/\psi_1 \in C_{c,\mathrm{even}}^\infty(\mathbb{R})$. Differentiating $\psi_1 \psi_1' w^2$ gives
$$(u')^2 + (1 - 6 s^2) u^2 - \psi_1^2 (w')^2 = (\psi_1 \psi_1' w^2)'. \tag{3.10}$$
Integrating over $\mathbb{R}$ and extending by density of $C_{c,\mathrm{odd}}^\infty(\mathbb{R})$ in $H^1_{\mathrm{odd}}(\mathbb{R})$ yields
$$\int_{-\infty}^\infty (u')^2\,dy \ge \int_{-\infty}^\infty (6 s^2 - 1) u^2\,dy \qquad \forall u \in H^1_{\mathrm{odd}}(\mathbb{R}). \tag{3.11}$$

**Step 2 (Schur-complement completion of the square).** Substituting (3.11) into (2.4) bounds the $u$-quadratic terms from below by
$$- (1 + 2 s^2) u^2 + (6 s^2 - 1) u^2 + \frac{4}{p} t^2 u^2 = \left(4 s^2 - 2 + \frac{4}{p} t^2\right) u^2 = \frac{D(t^2; p)}{p}\,u^2, \tag{3.12}$$
where we used $s^2 = 1 - t^2$, $a^2 = 1 - p$, and defined $D(t^2; p) := 2 p + 4(1 - p) t^2 > 0$ (strictly positive on $t \in [-1, 1]$ for all $p \in (0, 1)$). Completing the square in $u$ inside $Q_B(u, v)$ yields
$$Q_B(u, v) \ge \int_{-\infty}^\infty \left[ \frac{D(t^2; p)}{p}\left(u + \frac{4 a s t}{D(t^2; p)} v\right)^2 + (v')^2 + \mathrm{eff}(t^2; p)\,s^2 v^2 \right] dy, \tag{3.13}$$
where the effective Schur-complement coefficient of $s^2 v^2$ is
$$\mathrm{eff}(t^2; p) := -2 + \frac{4(1 - p)}{p}\left(1 - \frac{4 t^2}{2 p + 4(1 - p) t^2}\right). \tag{3.14}$$
A remarkable cancellation simplifies $\mathrm{eff}(t^2; p) + 6$: since $2p + 4(1-p)t^2 - 4t^2 = 2p(1 - 2t^2)$,
$$\begin{aligned}
\mathrm{eff}(t^2; p) + 6 &= 4 + \frac{8(1 - p)(1 - 2t^2)}{2p + 4(1 - p)t^2} \\
&= \frac{8p + 16(1 - p)t^2 + 8(1 - p) - 16(1 - p)t^2}{2p + 4(1 - p)t^2} = \frac{4}{p + 2(1 - p)t^2}.
\end{aligned} \tag{3.15}$$
Because $0 < p + 2(1 - p)t^2 \le 2 - p < 2$ for every $p \in (0, 1)$ and $t \in [-1, 1]$, we have $\mathrm{eff}(t^2; p) > -4 > -6$ uniformly on $\mathbb{R}$. Dropping the nonnegative completed square and the positive margin $\frac{4 s^2}{p + 2(1-p)t^2} v^2$ in (3.13) gives
$$Q_B(u, v) \ge \int_{-\infty}^\infty \left[ (v')^2 - 6 s(y)^2 v^2 \right] dy \qquad \forall (u, v) \in H^1_{\mathrm{odd}}(\mathbb{R}) \oplus H^1_{\mathrm{even}}(\mathbb{R}). \tag{3.16}$$

**Step 3 (Darboux spectral count for $H_2 := -\partial_y^2 - 6 s^2$ on $L^2_{\mathrm{even}}(\mathbb{R})$).** Consider the self-adjoint scalar operator $H_2 := -\partial_y^2 - 6\,\mathrm{sech}^2 y$ on $L^2_{\mathrm{even}}(\mathbb{R})$ with domain $H^2_{\mathrm{even}}(\mathbb{R})$. By Weyl's theorem, $\sigma_{\mathrm{ess}}(H_2) = [0, \infty)$, so $\sigma(H_2) \cap (-\infty, 0)$ consists purely of isolated eigenvalues of finite multiplicity. Direct differentiation shows $H_2 (s^2) = -4 s^2$. Suppose for contradiction that $H_2$ had a negative eigenvalue $\lambda < 0$ on the orthogonal complement $(\mathbb{R} s^2)^\perp \subset L^2_{\mathrm{even}}(\mathbb{R})$, with nonzero eigenfunction $v \in H^2_{\mathrm{even}}(\mathbb{R})$ satisfying $\langle v, s^2 \rangle_{L^2} = 0$ and $H_2 v = \lambda v$. Since $s^2 \in C^\infty(\mathbb{R})$ has bounded derivatives of all orders, differentiating $-v'' = (\lambda + 6 s^2) v$ gives $v \in C^\infty(\mathbb{R}) \cap H^3_{\mathrm{even}}(\mathbb{R})$. Define the Darboux ladder operator $A_2 := \partial_y + 2 t$, which reverses parity and maps $v$ to $w := A_2 v = v' + 2 t v \in H^2_{\mathrm{odd}}(\mathbb{R})$. Direct differentiation confirms the operator intertwining identity
$$A_2 H_2 v = A_2(-v'' - 6 s^2 v) = -(A_2 v)'' - 2 s^2 (A_2 v) = (-\partial_y^2 - 2 s^2) w. \tag{3.17}$$
Testing $(-\partial_y^2 - 2 s^2) w = \lambda w$ against $w \in H^1_{\mathrm{odd}}(\mathbb{R})$ yields $\lambda \|w\|_{L^2}^2 = Q_{\mathrm{odd}}(w) \ge 0$ by Lemma \ref{lem.positivity}. Since $\lambda < 0$, we must have $w = v' + 2 t v = 0$, which integrates via $(v / s^2)' = s^{-2}(v' + 2 t v) = 0$ to $v = c s^2$ for some constant $c$, contradicting $v \ne 0$ and $\langle v, s^2 \rangle_{L^2} = 0$.

Thus $\sigma(H_2|_{(\mathbb{R} s^2)^\perp}) \subset [0, \infty)$, and by the spectral theorem $\int_{-\infty}^\infty [(v')^2 - 6 s^2 v^2]\,dy \ge 0$ for every $v \in H^1_{\mathrm{even}}(\mathbb{R})$ with $\langle v, s^2 \rangle_{L^2} = 0$. Combining this with (3.16) proves $Q_B(u, v) \ge 0$ on the codimension-$1$ subspace $\ker\ell \subset \mathcal{D}(Q_B)$, where $\ell(u, v) := \langle v, s^2 \rangle_{L^2}$. By the Glazman / Courant-Fischer min-max theorem, no $2$-dimensional subspace of $\mathcal{D}(Q_B)$ can be strictly negative for $Q_B$, so $\dim \mathbf{1}_{(-\infty, 0)}(L_B) = \dim \mathbf{1}_{(-\infty, \sigma^2)}(H_B) \le 1$. $\square$

*Proof of Theorem 1.1.* Part (1) is Lemma \ref{lem.ess}. By Lemma \ref{lem.existence}, $\dim \mathbf{1}_{(-\infty, \sigma^2)}(H_B) \ge 1$, while by Lemma \ref{lem.uniqueness}, $\dim \mathbf{1}_{(-\infty, \sigma^2)}(H_B) \le 1$. Hence $H_B$ has a unique, simple discrete eigenvalue $E_1(\sigma) < \sigma^2$, which is strictly positive ($E_1(\sigma) > 0$) by Lemma \ref{lem.positivity}. $\square$

Figure 2 illustrates the two exact analytic certificates behind Lemmas \ref{lem.existence} and \ref{lem.uniqueness}: the negative variational trial polynomial $q(p)$ across $p \in (0, 1)$, and the uniform Schur-complement effective potential bound $\mathrm{eff}(t^2; p) > -4 > -6$.

![Exact analytic certificates for existence and uniqueness across all couplings $p = \sigma^2 \in (0, 1)$. Panel (a) plots the exact threshold quadratic form $q(p) = -p(17p^2 + p + 70)/105 < 0$ from Lemma 3.1, guaranteeing at least one bound state below $\sigma^2$ for every $p \in (0, 1)$. Panel (b) plots the Schur-complement effective potential $\mathrm{eff}(t^2; p) = -6 + 4/(p + 2(1-p)t^2)$ against $t = \tanh y$ for $-1 \le t \le 1$ and $p \in \{0.3, 0.5, 0.9\}$, illustrating that it remains strictly above the universal bound $-4$ (dotted) and well above the exact $n=2$ Pöschl-Teller floor $-6$ (dashed crimson).](figures/fig2_analytic_certificates.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots the cubic polynomial q(p) = -p(17 p^2 + p + 70)/105 from p=0 to p=1, starting at 0 and decreasing smoothly through negative values to -88/105 at p=1, with the region between q(p) and 0 shaded green. Panel (b) plots the effective potential eff(t^2; p) against t in [-1, 1] for p = 0.3, 0.5, and 0.9, all arch-shaped curves lying strictly above the horizontal dotted line at -4 and well above the dashed red line at -6.
-->

Together, these two analytic certificates close the spectral classification across all couplings before we turn to the supporting symbolic, formal, and numerical checks.

# Supporting Symbolic Verification, Lean 4 Formalization, and Numerical Benchmarks {#sec.verification}

We pair the analytic proof of Theorem 1.1 with three independent machine-checkable layers: supporting SymPy algebraic and differential checks with paired sabotage controls (`code/verify_mstb_tk2.py`), a standalone zero-sorry Lean 4.36.0 kernel (`lean/MstbTk2/`), and high-precision Taylor-Plücker ODE shooting sample benchmarks. Note that SymPy verifies selected algebraic and differential identities and `mpmath` computes sample numerical eigenvalues; neither checks Sobolev density, Weyl compactness, or Rayleigh-Ritz / Glazman min-max, which are proved analytically in Sections \ref{sec.operator} and \ref{sec.proof}.

## SymPy algebraic checks and paired sabotage controls {#sec.verification.sympy}

Running `python3 -B code/verify_mstb_tk2.py --self-test` executes seven exact symbolic checks in SymPy and six single-target sabotage self-tests:

1. **Exact symbolic identities (7/7 pass).** Confirms that $(\phi_0, \chi_0)$ solves the MSTB Euler-Lagrange equations identically; matches the Hessian entries (2.2) to the quadratic form (2.4); verifies the exact trial integral $q(p) = -p(17p^2 + p + 70)/105$; verifies the pointwise Pöschl-Teller total-derivative identities (3.7), (3.9), and (3.10); verifies the Darboux intertwining identity (3.17) and $H_2(s^2) = -4s^2$; and checks the Schur completion identity (3.13) and $\mathrm{eff}(t^2; p) + 6 = 4/(p + 2(1-p)t^2)$.
2. **Paired single-target sabotage controls (6/6 expected rejections).** Perturbing a single target in each check causes deterministic failure: `S1` (corrupted $\mathrm{TK2}$ profile via an extra $\tanh(\sigma x)$ factor), `S2` (altered trial coefficient $1/2 \to 1/3$), `S3` (altered Pöschl-Teller potential $6 \to 5$), `S4` (overtight Schur bound $-6 \to -1$ tested at $p = 0.9, t^2 = 1$ where $\mathrm{eff} = -26/11$), `S5` (doubled coupling scale $4 \to 8$ via `coupling_sign = 2` in shooting), and `S6` (perturbed eigenvalue $\kappa$ by $10^{-12}$ exceeding the $10^{-20}$ residual gate). Before `S5` and `S6`, an unperturbed baseline assertion at identical shooting settings ($40$-digit working precision, degree $45$, $y_{\max} = 48$) verifies a residual of $1.12 \times 10^{-25} < 10^{-20}$.

Together, the exact symbolic identities and paired single-target sabotage rejections verify the algebraic and shooting foundation before turning to the formal kernel.

## Standalone Lean 4.36.0 kernel {#sec.verification.lean}

The Lean 4.36.0 package `lean/MstbTk2/` (with zero Mathlib dependency, zero `sorry`, and zero `native_decide`) formally certifies the ordered-field variational bounds, integer polynomial moments, Schur-complement identities, and abstract planar codimension-$1$ spectral counting assembly. Ten exported theorems pass `lake build`, `lake env leanchecker MstbTk2` (exit 0), and `AxiomsCheck.lean` using only standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`):

- `MstbTk2.trial_quadratic_form_neg`: proves $q(p) < 0$ for all $p > 0$ in any ordered field.
- `MstbTk2.coupling_cancellation_exact`: certifies via exact `Int` polynomial list arithmetic (`decide`) that $t P_u + 2v = p(1 - 2t^2)$.
- `MstbTk2.trial_integral_coefficients_exact`: certifies via `decide` that the weighted moments on $[-1, 1]$ sum to $-12p(17p^2 + p + 70)$ over common denominator $1260$ (the interpretation of the fixed weights $630/(k+1)$ as definite integrals on $[-1, 1]$ is external).
- `MstbTk2.schur_odd_channel_pos`: proves $D(t^2; p) > 0$ in any ordered field for $0 < p < 1$ and $t^2 \ge 0$.
- `MstbTk2.schur_effective_potential_gt_neg6`: proves $\mathrm{eff}(t^2; p) > -6$ in any ordered field for $0 < p < 1$ and $t^2 \ge 0$.
- `MstbTk2.schur_completion_cleared_identity`: proves the exact cleared-denominator Schur completion of the square over `Int` with $a^2 = 1 - p$ and $s^2 + t^2 = 1$ (since $0 < p < 1$ has no integer instances, specialization to real $p \in (0, 1)$ follows because the same polynomial identity holds in any commutative ring).
- `MstbTk2.positivity_strict`: formalizes the kernel-exclusion argument proving $Q_H > 0$ on nonzero vectors.
- `MstbTk2.codimension_one_no_2d_negative_subspace`: proves that for any two linearly independent vectors $w_1, w_2$, there exist explicit span coefficients $(c_1, c_2)$ with $x = c_1 w_1 + c_2 w_2 \ne 0$ and $Q_B(x) \ge 0$.
- `MstbTk2.no_strictly_negative_2d_plane`: regression check deriving `False` from strict negativity of all nonzero combinations in $\mathrm{span}(w_1, w_2)$.
- `MstbTk2.unique_simple_shape_mode_assembly`: combines existence, positivity, and codimension-$1$ nonnegativity into the abstract spectral counting theorem.

Analytic functional-analytic bridges (Sobolev density, compact perturbation Weyl theorem, Rayleigh-Ritz / Glazman min-max, and the relation connecting the abstract shifted/unshifted forms and spectral projections) are proved in Sections \ref{sec.operator} and \ref{sec.proof} and lie outside the standalone Lean kernel.

## Forty-digit Taylor-Plücker benchmark table {#sec.verification.benchmarks}

To provide high-precision sample reference eigenvalues across the coupling range $\sigma \in (0, 1)$, we propagate the $2$-dimensional decaying subspace of $L_B \Psi = -\kappa^2 \Psi$ in $6$-dimensional Plücker exterior-product coordinates (ordered $(P_{01}, P_{02}, P_{03}, P_{12}, P_{13}, P_{23})$ for state vector $(u, u', v, v')$) backward from $y_{\max} = 52$ and $y_{\max} = 60$ to $y = 0$ using a degree-$66$ Taylor integrator (step $h = 0.25$, working precision $70$ decimal digits in `mpmath`), normalizing at each step to prevent exponential growth of the decaying subspace from saturating precision. At $y = 0$, the Sector B matching condition $u(0) = v'(0) = 0$ reduces to the vanishing of the single Plücker coordinate $P_{03}(0; \kappa) = 0$. To check for common step, order, domain, and working-precision bias, we also run an independent comparison at $78$-digit working precision with $y_{\max} = 64$, $h = 0.20$, and degree $74$ across all ten benchmark couplings $\sigma \in \{0.10, 0.20, \dots, 0.95\}$, finding that the largest observed difference $|k_{\mathrm{ref}} - k_{60}|$ is approximately $7.17 \times 10^{-49}$ (strictly bounded above by $7.18 \times 10^{-49}$, well within the $10^{-45}$ test threshold) and exact agreement on all $40$ printed significant digits of both $\kappa(\sigma)$ and $E_1(\sigma)$ (`results/verify_all.txt`, which also archives $46$ guard digits). Together with $|k_{60} - k_{52}| \le 2.31 \times 10^{-44}$, this locks every printed $40$-significant-digit entry in Tables 1 and 2 (note that the normalized shooting residual at $y = 0$ checks boundary matching and is not itself a rigorous eigenvalue error bound).

| $\sigma$ | $\kappa(\sigma)$ ($40$ significant digits) |
|:------:|:------------------------------------------------------------------------|
| $0.10$ | $0.003380110119151725865226191916659196572150$ |
| $0.20$ | $0.01410555444042258929164251295002947459705$ |
| $0.30$ | $0.03412276488044156007693676309163374616443$ |
| $0.40$ | $0.06739322835559712395510031838206641060482$ |
| $0.50$ | $0.1212306593017225876726050166126897407746$ |
| $0.60$ | $0.2083176535166947969836794960419446653259$ |
| $0.70$ | $0.3467374796457497481736249918423950057846$ |
| $0.80$ | $0.5465677858501304544038347638574439625621$ |
| $0.90$ | $0.7810170858797029717764933452976439829121$ |
| $0.95$ | $0.8948596017356729734289915868471101522339$ |

: Converged Taylor-Plücker decay parameters $\kappa(\sigma)$ across $\sigma \in [0.10, 0.95]$ ($y_{\max} = 60$, degree $66$, step $h = 0.25$, $70$-digit working precision; archived in `results/verify_all.txt`).

Using the decay parameters in Table 1, Table 2 records the corresponding $40$-significant-digit Sector B eigenvalues $E_1(\sigma) = \sigma^2(1 - \kappa(\sigma)^2)$.

| $\sigma$ | $E_1(\sigma) = \sigma^2(1 - \kappa(\sigma)^2)$ ($40$ significant digits) |
|:------:|:------------------------------------------------------------------------|
| $0.10$ | $0.009999885748555824081055742468162191498534$ |
| $0.20$ | $0.03999204133335713098295527089645681990288$ |
| $0.30$ | $0.08989520732252226936758055503425412656521$ |
| $0.40$ | $0.1592733044434896543634960016633073014175$ |
| $0.50$ | $0.2463257818113174156578732788167056322978$ |
| $0.60$ | $0.3443773518839873865179243890550278171749$ |
| $0.70$ | $0.4310888289023675067539981264559418967557$ |
| $0.80$ | $0.4488087395013669986740373028608044907522$ |
| $0.90$ | $0.3159099723668211050171625233852127190723$ |
| $0.95$ | $0.1798017295962791582472361328447038612828$ |

: High-precision Sector B shape-mode eigenvalues $E_1(\sigma)$ across $\sigma \in [0.10, 0.95]$ (archived in `results/verify_all.txt`).

Table 3 summarizes the sub-threshold binding gap, domain-truncation sensitivity, Plücker boundary residual, and weak-coupling scaling ratio across the same ten benchmark points.

| $\sigma$ | $\sigma^2 - E_1(\sigma)$ | $|k_{60} - k_{52}|$ | Residual at $y = 0$ | $\frac{\sigma^2 - E_1(\sigma)}{\sigma^6/9}$ |
|:------:|:--------------------------:|:-------------------:|:-------------------:|:-------------------------------------------:|
| $0.10$ | $1.14251444\times 10^{-7}$ | $2.31\times 10^{-44}$ | $6.22\times 10^{-70}$ | $1.02826300$ |
| $0.20$ | $7.95866664\times 10^{-6}$ | $4.45\times 10^{-45}$ | $5.33\times 10^{-70}$ | $1.11918750$ |
| $0.30$ | $1.04792677\times 10^{-4}$ | $4.30\times 10^{-46}$ | $7.58\times 10^{-72}$ | $1.29373676$ |
| $0.40$ | $7.26695557\times 10^{-4}$ | $1.17\times 10^{-47}$ | $2.70\times 10^{-71}$ | $1.59674317$ |
| $0.50$ | $3.67421819\times 10^{-3}$ | $4.01\times 10^{-50}$ | $3.13\times 10^{-71}$ | $2.11634968$ |
| $0.60$ | $1.56226481\times 10^{-2}$ | $4.53\times 10^{-54}$ | $1.75\times 10^{-71}$ | $3.01362811$ |
| $0.70$ | $5.89111711\times 10^{-2}$ | $2.52\times 10^{-60}$ | $3.41\times 10^{-71}$ | $4.50663023$ |
| $0.80$ | $1.91191260\times 10^{-1}$ | $2.32\times 10^{-69}$ | $3.77\times 10^{-72}$ | $6.56403101$ |
| $0.90$ | $4.94090028\times 10^{-1}$ | $0^*$ | $1.27\times 10^{-71}$ | $8.36745800$ |
| $0.95$ | $7.22698270\times 10^{-1}$ | $0^*$ | $1.35\times 10^{-71}$ | $8.84826036$ |

: Sub-threshold binding gap $\sigma^2 - E_1(\sigma)$, domain-truncation difference $|k_{60} - k_{52}|$, Plücker shooting residual at $y = 0$, and weak-coupling ratio $(\sigma^2 - E_1(\sigma))/(\sigma^6 / 9)$ (from `results/verify_all.txt`). $^*$Unresolved at $70$-digit working precision.

*Remark (Weak-coupling numerical scaling).* The benchmark data in Tables 2 and 3 indicate that as $\sigma \to 0^+$, the dimensionless ratio $(\sigma^2 - E_1(\sigma))/(\sigma^6 / 9)$ approaches unity monotonically from above ($1.29373676$ at $\sigma = 0.30$, $1.11918750$ at $\sigma = 0.20$, and $1.02826300$ at $\sigma = 0.10$). Establishing the exact leading coefficient $\sigma^6 / 9$ analytically via threshold resolvent expansion is separate from Theorem 1.1, which holds unconditionally across all $\sigma \in (0, 1)$.

# Concluding remarks {#sec.concluding}

We have proved analytically that for every coupling $\sigma \in (0, 1)$, the linearized Sector B Hessian $H_B$ of the MSTB two-component kink $\mathrm{TK2}$ has essential spectrum $[\sigma^2, \infty)$ and possesses a unique, simple, strictly positive discrete shape mode $E_1(\sigma) \in (0, \sigma^2)$. Unlike finite-box numerical continuation or local perturbative expansions, the proof covers the entire open coupling interval $\sigma \in (0, 1)$ in one stroke via an explicit negative trial pair at threshold, two Pöschl-Teller positivity factorizations, and a Schur-complement reduction to the $n = 2$ Pöschl-Teller operator $-\partial_y^2 - 6\,\mathrm{sech}^2 y$.

Two scope boundaries apply to Theorem 1.1. First, the result governs the linearized parity-Sector B perturbations ($\delta\phi$ odd, $\delta\chi$ even) around $\mathrm{TK2}$ on $\sigma \in (0, 1)$; Sector A ($\delta\phi$ even, $\delta\chi$ odd) contains the translation zero mode and lies in the orthogonal parity subspace. Second, the theorem addresses the single-kink linear spectrum rather than nonlinear multi-kink collisions or quantum loop corrections [AMNQ23, AMN24, EGW25], for which the existence and uniqueness of $E_1(\sigma)$ supplies the spectral foundation.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/mstb-tk2-kink-unique-shape-mode (DOI: 10.5281/zenodo.25798681). All verification scripts, Lean 4 proofs, figure generators, and archived outputs live in `code/`, `lean/`, `figures/`, and `results/`. Run `python3 -B code/verify_mstb_tk2.py --self-test` (exact SymPy + 6/6 sabotage rejections), `python3 -B code/verify_mstb_tk2.py --all` (40-digit Taylor-Plücker benchmark sweep), `lake build && lake env leanchecker MstbTk2 && lake env lean AxiomsCheck.lean` inside `lean/` (Lean 4.36.0 kernel check), or `bash verify.sh` (full suite and `results/SHA256SUMS` digest check).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Alberto Alonso-Izquierdo, Juan Mateos Guilarte, Luis Miguel Nieto, and collaborators, whose investigations of MSTB kink manifolds, internal modes, and wobbling kink dynamics [AIM98, AI19, AMNQ23, AMN24, AMN25] led us to the universal Sector B shape-mode classification proved in this paper.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[AGMV26]** A. Alonso-Izquierdo, M. A. González León, A. González-Parra, and J. Martín-Vaquero, *BPS and semi-BPS kink families in two-component scalar field theories with fourth-degree polynomial potentials*, Chaos, Solitons & Fractals **210** (2026), 118570, doi:10.1016/j.chaos.2026.118570.

**[AI18]** A. Alonso-Izquierdo, *Reflection, transmutation, annihilation, and resonance in two-component kink collisions*, Phys. Rev. D **97** (2018), 045016, doi:10.1103/physrevd.97.045016.

**[AI19]** A. Alonso Izquierdo, *Kink dynamics in the MSTB model*, Phys. Scr. **94** (2019), 085302, doi:10.1088/1402-4896/ab1184.

**[AIM98]** A. Alonso Izquierdo, M. A. González León, and J. Mateos Guilarte, *Kink manifolds in (1+1)-dimensional scalar field theory*, J. Phys. A: Math. Gen. **31** (1998), 209-229, doi:10.1088/0305-4470/31/1/021.

**[AMN24]** A. Alonso-Izquierdo, D. Miguélez-Caballero, and L. M. Nieto, *Wobbling kinks and shape mode interactions in a coupled two-component $\phi^4$ theory*, Chaos, Solitons & Fractals **178** (2024), 114373, doi:10.1016/j.chaos.2023.114373.

**[AMN25]** A. Alonso-Izquierdo, D. Miguélez-Caballero, and L. M. Nieto, *Scattering between orthogonally wobbling kinks*, Physica D **471** (2025), 134438, doi:10.1016/j.physd.2024.134438.

**[AMNQ23]** A. Alonso-Izquierdo, D. Miguélez-Caballero, L. M. Nieto, and J. Queiroga-Nunes, *Wobbling kinks in a two-component scalar field theory: Interaction between shape modes*, Physica D **443** (2023), 133590, doi:10.1016/j.physd.2022.133590.

**[BC89]** L. J. Boya and J. Casahorran, *Normal-mode diagonalization for two-component topological kinks*, Phys. Rev. A **39** (1989), 4298-4300, doi:10.1103/physreva.39.4298.

**[CSBT79]** J. F. Currie, S. Sarker, A. R. Bishop, and S. E. Trullinger, *Statistical mechanics of one-dimensional complex scalar fields with phase anisotropy*, Phys. Rev. A **20** (1979), 2213-2223, doi:10.1103/physreva.20.2213.

**[EGW25]** J. Evslin, A. García Martín-Caro, and A. Wereszczyński, *Instanton corrections to the MSTB Kink mass*, J. High Energ. Phys. **2025** (2025), 173, doi:10.1007/jhep04(2025)173.

**[IT85]** H. Ito and H. Tasaki, *Stability theory for nonlinear Klein-Gordon kinks and Morse's index theorem*, Phys. Lett. A **113** (1985), 179-182, doi:10.1016/0375-9601(85)90134-3.

**[Ito85]** H. Ito, *Kink energy sum rule in a two-component scalar field model of 1 + 1 dimensions*, Phys. Lett. A **112** (1985), 119-123, doi:10.1016/0375-9601(85)90670-x.

**[Mon76]** C. Montonen, *On solitons with an Abelian charge in scalar field theories*, Nucl. Phys. B **112** (1976), 349-357, doi:10.1016/0550-3213(76)90537-x.

**[Raj79]** R. Rajaraman, *Solitons of Coupled Scalar Field Theories in Two Dimensions*, Phys. Rev. Lett. **42** (1979), 200-204, doi:10.1103/physrevlett.42.200.

**[STB76]** S. Sarker, S. E. Trullinger, and A. R. Bishop, *Solitary-wave solution for a complex one-dimensional field*, Phys. Lett. A **59** (1976), 255-258, doi:10.1016/0375-9601(76)90784-2.

**[WB08]** S. R. Woodford and I. V. Barashenkov, *Stability of the Bloch wall via the Bogomolnyi decomposition in elliptic coordinates*, J. Phys. A: Math. Theor. **41** (2008), 185203, doi:10.1088/1751-8113/41/18/185203.
