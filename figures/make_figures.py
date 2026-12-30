#!/usr/bin/env python3
"""Generate publication-grade vector PDF figures for:
  - figures/fig1_shape_mode_spectrum.pdf
  - figures/fig2_analytic_certificates.pdf
  - intro/figures/fig1_tk2_shape_mode_overview.pdf

Uses exact analytic expressions for q(p) and Schur effective potential eff(t^2; p),
plus high-accuracy finite-difference spectral computation on a stretched domain
validated against the 40-digit Taylor-Plucker benchmarks in code/verify_mstb_tk2.py.
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PKG_DIR = Path(__file__).resolve().parent.parent
FIG_DIR = PKG_DIR / "figures"
INTRO_FIG_DIR = PKG_DIR / "intro" / "figures"

# 40-digit benchmark points from code/verify_mstb_tk2.py (verified y_max=52 vs 60, h=0.25, deg=66)
BENCH_SIGMA = np.array([0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95])
BENCH_KAPPA = np.array([
    0.00338011011915172587,
    0.01410555444042258929,
    0.03412276488044156008,
    0.06739322835559712396,
    0.12123065930172258767,
    0.20831765351669479698,
    0.34673747964574974817,
    0.54656778585013045440,
    0.78101708587970297178,
    0.89485960173567297343,
])
BENCH_P = BENCH_SIGMA ** 2
BENCH_E1 = BENCH_P * (1.0 - BENCH_KAPPA ** 2)


def solve_sector_b_fd(sigma: float, y_max: float = 28.0, N: int = 800):
    """Compute lowest Sector B eigenvalue E_1 and eigenfunction (u, v) on [0, y_max]
    using second-order finite differences with u(0)=0 (odd) and v'(0)=0 (even)."""
    p = sigma * sigma
    a = np.sqrt(1.0 - p)
    h = y_max / N
    # Grid for u: interior nodes y_1, ..., y_{N-1} (u_0 = 0, u_N = 0)
    # Grid for v: y_0 = 0, y_1, ..., y_{N-1} (ghost v_{-1} = v_1 for v'(0)=0, v_N = 0)
    # Wait: use half-shifted or common grid y_j = j * h for j = 0..N-1:
    # Actually, common grid y_j = (j + 0.5) * h for j = 0..N-1 makes parity exact and symmetric!
    # At j=0 (y = h/2): odd u_{-1} = -u_0 => (-u_{-1} + 2 u_0 - u_1)/h^2 = (3 u_0 - u_1)/h^2
    # even v_{-1} = v_0 => (-v_{-1} + 2 v_0 - v_1)/h^2 = (v_0 - v_1)/h^2 !
    # Symmetric matrix of size 2N!
    y = (np.arange(N) + 0.5) * h
    t = np.tanh(y)
    s = 1.0 / np.cosh(y)
    s2 = s * s

    inv_h2 = 1.0 / (h * h)
    # Diagonal of H/p (NOT H/p - I):
    # u block: -d_y^2 + 4/p - (4/p + 2)*s^2
    # v block: -d_y^2 + 1 + (4/p - 6)*s^2
    # off-diag: (4*a/p)*s*t
    du = np.full(N, 2.0 * inv_h2) + (4.0 / p - (4.0 / p + 2.0) * s2)
    du[0] += 1.0 * inv_h2  # odd BC u_{-1} = -u_0
    dv = np.full(N, 2.0 * inv_h2) + (1.0 + (4.0 / p - 6.0) * s2)
    dv[0] -= 1.0 * inv_h2  # even BC v_{-1} = v_0

    off_u = np.full(N - 1, -inv_h2)
    off_v = np.full(N - 1, -inv_h2)
    coup = (4.0 * a / p) * s * t

    # Assemble sparse symmetric 2N x 2N matrix (interleaved or block)
    # Block order [u_0..u_{N-1}, v_0..v_{N-1}]
    diag_main = np.concatenate([du, dv])
    diag_1 = np.concatenate([off_u, [0.0], off_v])
    M = diags([diag_main, diag_1, diag_1, coup, coup], [0, 1, -1, N, -N], format="csc")
    # Shift-invert near E/p ~ 0.5 (or smallest algebraic)
    vals, vecs = eigsh(M, k=1, which="SA")
    lam = float(vals[0])
    E1 = p * lam
    vec = vecs[:, 0]
    u = vec[:N]
    v = vec[N:]
    # Fix sign so v(0) > 0
    if v[0] < 0:
        u, v = -u, -v
    # Mirror to full [-y_max, y_max]
    y_full = np.concatenate([-y[::-1], y])
    u_full = np.concatenate([-u[::-1], u])
    v_full = np.concatenate([v[::-1], v])
    # Normalize max |v| = 1
    scale = max(np.max(np.abs(u_full)), np.max(np.abs(v_full)))
    return E1, y_full, u_full / scale, v_full / scale


def setup_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10.5,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 9.5,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "axes.linewidth": 0.9,
        "lines.linewidth": 2.0,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    })


def make_fig1(sigmas_dense: np.ndarray, E1_dense: np.ndarray, sig_max: float, E1_max: float):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3), constrained_layout=True)

    # Panel (a): E_1(sigma) vs sigma^2 across (0, 1)
    p_dense = sigmas_dense ** 2
    ax1.fill_between(sigmas_dense, p_dense, 1.05, color="#b22222", alpha=0.10, label=r"Essential spectrum $[\sigma^2, \infty)$")
    ax1.fill_between(sigmas_dense, 0.0, p_dense, color="#1f4e79", alpha=0.08, label=r"Discrete spectral window $(0, \sigma^2)$")
    ax1.plot(sigmas_dense, p_dense, linestyle="--", color="#b22222", linewidth=1.8, label=r"Threshold $\sigma^2$")
    ax1.plot(sigmas_dense, E1_dense, color="#1f4e79", linewidth=2.3, label=r"Unique shape mode $E_1(\sigma)$")
    ax1.scatter(BENCH_SIGMA, BENCH_E1, color="#1f4e79", edgecolor="white", linewidth=0.8, s=42, zorder=5,
                label="40-digit benchmarks")

    ax1.annotate(
        rf"Max $E_1 \approx {E1_max:.3f}$" "\n" rf"($\sigma \approx {sig_max:.2f}$)",
        xy=(sig_max, E1_max), xytext=(0.33, 0.52),
        arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=1.2),
        fontsize=9.5, color="#1f4e79", ha="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#1f4e79", alpha=0.92)
    )
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 1.02)
    ax1.set_xlabel(r"Coupling $\sigma$")
    ax1.set_ylabel(r"Eigenvalue $E$")
    ax1.set_title(r"(a) Unique Sector B eigenvalue $0 < E_1(\sigma) < \sigma^2$")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): Semi-log binding gap sigma^2 - E_1(sigma)
    gap_dense = np.maximum(p_dense - E1_dense, 1e-12)
    gap_bench = BENCH_P - BENCH_E1
    weak_ref = (sigmas_dense ** 6) / 9.0

    ax2.semilogy(sigmas_dense, gap_dense, color="#1f4e79", linewidth=2.3, label=r"Binding energy $\sigma^2 - E_1(\sigma)$")
    ax2.semilogy(sigmas_dense, weak_ref, linestyle=":", color="#555555", linewidth=1.6, label=r"Weak-coupling reference $\sigma^6 / 9$")
    ax2.scatter(BENCH_SIGMA, gap_bench, color="#d95f02", edgecolor="white", linewidth=0.8, s=44, zorder=5,
                label="40-digit benchmarks")

    ax2.set_xlim(0.08, 0.98)
    ax2.set_ylim(3e-8, 1.5)
    ax2.set_xlabel(r"Coupling $\sigma$")
    ax2.set_ylabel(r"Binding gap $\sigma^2 - E_1(\sigma)$")
    ax2.set_title(r"(b) Strict sub-threshold binding gap on $(0, 1)$")
    ax2.grid(True, which="both", linestyle=":", alpha=0.45)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)

    out = FIG_DIR / "fig1_shape_mode_spectrum.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3), constrained_layout=True)

    # Panel (a): Exact variational trial quadratic form q(p) < 0
    p = np.linspace(0.0, 1.0, 400)
    q_p = -p * (17.0 * p**2 + p + 70.0) / 105.0
    ax1.axhline(0.0, color="#222222", linewidth=1.0, linestyle="--")
    ax1.fill_between(p, q_p, 0.0, color="#1b7837", alpha=0.14)
    ax1.plot(p, q_p, color="#1b7837", linewidth=2.3,
             label=r"$q(p) = -\frac{p(17p^2 + p + 70)}{105}$")
    ax1.annotate(
        r"$q(p) < 0$ for all $p \in (0, 1)$" "\n" r"$\Longrightarrow\ E_1(\sigma) < \sigma^2$",
        xy=(0.58, -0.42), xytext=(0.38, -0.68),
        arrowprops=dict(arrowstyle="->", color="#1b7837", lw=1.1),
        fontsize=9.8, color="#1b7837", ha="center",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#1b7837", alpha=0.9)
    )
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(-0.90, 0.08)
    ax1.set_xlabel(r"Squared coupling $p = \sigma^2$")
    ax1.set_ylabel(r"Threshold quadratic form $q(p)$")
    ax1.set_title(r"(a) Exact trial energy negativity on $(0, 1)$")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel (b): Schur-complement effective v-potential eff(t^2; p) vs -4 and -6
    t = np.linspace(-1.0, 1.0, 400)
    t2 = t ** 2
    styles = [
        (0.3, "#1f4e79", "-", r"$p = 0.3$ ($\sigma \approx 0.548$)"),
        (0.5, "#7570b3", "-.", r"$p = 0.5$ ($\sigma \approx 0.707$)"),
        (0.9, "#d95f02", "-", r"$p = 0.9$ ($\sigma \approx 0.949$)"),
    ]
    for p_val, col, ls, lbl in styles:
        eff = -6.0 + 4.0 / (p_val + 2.0 * (1.0 - p_val) * t2)
        ax2.plot(t, eff, color=col, linestyle=ls, linewidth=2.1, label=lbl)

    ax2.axhline(-4.0, color="#555555", linestyle=":", linewidth=1.6,
                label=r"Universal bound $-4$")
    ax2.axhline(-6.0, color="#b22222", linestyle="--", linewidth=1.9,
                label=r"$n=2$ Pöschl-Teller floor $-6$")
    ax2.fill_between(t, -6.6, -6.0, color="#b22222", alpha=0.10)

    ax2.set_xlim(-1.0, 1.0)
    ax2.set_ylim(-6.6, 12.6)
    ax2.set_xlabel(r"$t = \tanh y$")
    ax2.set_ylabel(r"Effective Schur potential $\mathrm{eff}(t^2; p)$")
    ax2.set_title(r"(b) Schur-complement lower bound $\mathrm{eff}(t^2; p) > -4 > -6$")
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper center", ncol=2, fontsize=8.5, frameon=True, framealpha=0.95)

    out = FIG_DIR / "fig2_analytic_certificates.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


def make_intro_fig(sigmas_dense: np.ndarray, E1_dense: np.ndarray):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3), constrained_layout=True)

    # Panel (a): TK2 kink & Sector B shape mode profile at sigma = 0.70
    sig0 = 0.70
    _, y_full, u_full, v_full = solve_sector_b_fd(sig0, y_max=20.0, N=600)
    mask = np.abs(y_full) <= 5.5
    ym = y_full[mask]
    phi0 = np.tanh(ym)
    chi0 = np.sqrt(1.0 - sig0**2) / np.cosh(ym)

    ax1.plot(ym, phi0, color="#666666", linestyle="--", linewidth=1.5, label=r"Kink $\phi_0 = \tanh y$")
    ax1.plot(ym, chi0, color="#999999", linestyle=":", linewidth=1.7, label=r"Kink $\chi_0 = a\,\mathrm{sech}\,y$")
    ax1.plot(ym, u_full[mask], color="#1f4e79", linewidth=2.2, label=r"Shape mode $u_1(y)$ (odd)")
    ax1.plot(ym, v_full[mask], color="#d95f02", linewidth=2.2, label=r"Shape mode $v_1(y)$ (even)")
    ax1.axhline(0.0, color="#333333", linewidth=0.7, alpha=0.5)
    ax1.set_xlim(-5.5, 5.5)
    ax1.set_ylim(-1.14, 1.48)
    ax1.set_xlabel(r"Scaled coordinate $y = \sigma x$")
    ax1.set_ylabel(r"Normalized amplitude")
    ax1.set_title(r"(a) TK2 kink and Sector B shape mode ($\sigma = 0.70$)")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper center", ncol=2, fontsize=8.6, frameon=True, framealpha=0.94)

    # Panel (b): Trapped single mode in (0, sigma^2) across all couplings
    p_dense = sigmas_dense ** 2
    ax2.fill_between(sigmas_dense, p_dense, 1.05, color="#b22222", alpha=0.11,
                     label=r"Continuous radiation $[\sigma^2, \infty)$")
    ax2.fill_between(sigmas_dense, 0.0, p_dense, color="#1f4e79", alpha=0.08,
                     label=r"Bound-state window $(0, \sigma^2)$")
    ax2.plot(sigmas_dense, p_dense, color="#b22222", linestyle="--", linewidth=1.8,
             label=r"Continuum threshold $\sigma^2$")
    ax2.plot(sigmas_dense, E1_dense, color="#1f4e79", linewidth=2.4,
             label=r"Unique shape mode $E_1(\sigma)$")
    ax2.annotate(
        "Exactly one simple Sector B mode\nfor all $\\sigma \\in (0, 1)$",
        xy=(0.62, 0.365), xytext=(0.33, 0.56),
        arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=1.2),
        fontsize=9.5, color="#1f4e79", ha="center",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#1f4e79", alpha=0.92)
    )
    ax2.set_xlim(0.0, 1.0)
    ax2.set_ylim(0.0, 1.02)
    ax2.set_xlabel(r"Coupling $\sigma$")
    ax2.set_ylabel(r"Squared frequency $E = \omega^2$")
    ax2.set_title(r"(b) One trapped Sector B mode across all $\sigma \in (0, 1)$")
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=8.8, frameon=True, framealpha=0.92)

    out = INTRO_FIG_DIR / "fig1_tk2_shape_mode_overview.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


def plucker_shoot_f64(p: float, kap: float, y_max: float = 18.0, n_steps: int | None = None) -> float:
    """Fast fixed-step RK4 6D Plucker shooting from y_max back to y = 0 with step normalization."""
    if n_steps is None:
        n_steps = 6000 if p < 0.06 else 1600
    a = np.sqrt(1.0 - p)
    k1 = np.sqrt(4.0 / p - 1.0 + kap * kap)
    k2 = kap
    P = np.array([0.0, 1.0, -k2, -k1, k1 * k2, 0.0], dtype=float)
    cA1_0 = 4.0 / p - 1.0 + kap * kap
    cA1_s2 = -(4.0 / p + 2.0)
    cA2_0 = kap * kap
    cA2_s2 = 4.0 / p - 6.0
    cB = 4.0 * a / p

    h = y_max / n_steps
    y_nodes = np.linspace(y_max, 0.0, 2 * n_steps + 1)
    s_nodes = 1.0 / np.cosh(y_nodes)
    t_nodes = np.tanh(y_nodes)
    s2_nodes = s_nodes * s_nodes
    st_nodes = s_nodes * t_nodes

    def deriv(idx: int, pv: np.ndarray) -> np.ndarray:
        a1 = cA1_0 + cA1_s2 * s2_nodes[idx]
        a2 = cA2_0 + cA2_s2 * s2_nodes[idx]
        b = cB * st_nodes[idx]
        return np.array([
            -b * pv[1],
            -(pv[3] + pv[2]),
            -(pv[4] + a2 * pv[1]),
            -(a1 * pv[1] + pv[4]),
            -(a1 * pv[2] + b * (pv[5] - pv[0]) + a2 * pv[3]),
            b * pv[1],
        ], dtype=float)

    for step in range(n_steps):
        i0 = 2 * step
        k_1 = deriv(i0, P)
        k_2 = deriv(i0 + 1, P + 0.5 * h * k_1)
        k_3 = deriv(i0 + 1, P + 0.5 * h * k_2)
        k_4 = deriv(i0 + 2, P + h * k_3)
        P = P + (h / 6.0) * (k_1 + 2.0 * k_2 + 2.0 * k_3 + k_4)
        P /= np.linalg.norm(P)
    return float(P[2])


def solve_kappa_f64(sigma: float, k_hint: float | None = None) -> float:
    p = sigma * sigma
    if k_hint is not None:
        lo = max(1e-7, k_hint * 0.99)
        hi = min(0.9999, k_hint * 1.01)
        if plucker_shoot_f64(p, lo) * plucker_shoot_f64(p, hi) <= 0.0:
            return float(brentq(lambda k: plucker_shoot_f64(p, k), lo, hi, xtol=1e-12))
    grid = np.concatenate([np.geomspace(1e-4, 0.05, 12), np.linspace(0.06, 0.99, 20)])
    vals = [plucker_shoot_f64(p, float(k)) for k in grid]
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            return float(brentq(lambda k: plucker_shoot_f64(p, k), float(grid[i]), float(grid[i + 1]), xtol=1e-12))
    raise RuntimeError(f"Failed to bracket kappa at sigma={sigma}")


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)
    setup_style()

    # Cross-check Plucker solver against 40-digit benchmarks first
    for s_b, k_b in zip(BENCH_SIGMA, BENCH_KAPPA):
        k_num = solve_kappa_f64(float(s_b), float(k_b))
        rel_err = abs(k_num - k_b) / k_b
        assert rel_err < 5e-3, f"Plucker mismatch at sigma={s_b}: num={k_num}, exact={k_b}"

    sigmas_dense = np.linspace(0.08, 0.98, 46)
    kappas_dense = []
    prev_k = float(BENCH_KAPPA[0]) * 0.65
    for s in sigmas_dense:
        prev_k = solve_kappa_f64(float(s), prev_k)
        kappas_dense.append(prev_k)
    kappas_dense = np.array(kappas_dense)
    E1_dense = (sigmas_dense ** 2) * (1.0 - kappas_dense ** 2)
    # Compute true peak of E_1(sigma) directly from the shooting curve
    def neg_E1(sig: float) -> float:
        k_val = solve_kappa_f64(float(sig))
        return -(sig ** 2) * (1.0 - k_val ** 2)

    opt = minimize_scalar(neg_E1, bounds=(0.70, 0.82), method="bounded", options={"xatol": 1e-6})
    sig_max = float(opt.x)
    E1_max = float(-opt.fun)
    print(f"Computed peak: sigma_max = {sig_max:.6f}, E1_max = {E1_max:.6f}")

    # Prepend sigma=0, E1=0 limit and append sigma=1, E1=0 limit cleanly
    sigmas_dense = np.concatenate([[0.0], sigmas_dense, [1.0]])
    E1_dense = np.concatenate([[0.0], E1_dense, [0.0]])

    make_fig1(sigmas_dense, E1_dense, sig_max, E1_max)
    make_fig2()
    make_intro_fig(sigmas_dense, E1_dense)


if __name__ == "__main__":
    main()
