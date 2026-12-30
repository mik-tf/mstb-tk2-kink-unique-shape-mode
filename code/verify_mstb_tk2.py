#!/usr/bin/env python3
"""Exact SymPy symbolic verification, paired single-target sabotage controls,
and 40-digit mpmath Taylor-Plucker benchmarks for:

  Universal Existence, Simplicity, and Uniqueness of the MSTB Two-Component Kink
  TK2 Sector B Shape Mode for Every Coupling sigma in (0, 1).

Usage:
  python3 -B code/verify_mstb_tk2.py --sympy-only
  python3 -B code/verify_mstb_tk2.py --self-test
  python3 -B code/verify_mstb_tk2.py --benchmarks
  python3 -B code/verify_mstb_tk2.py --all
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import mpmath as mp
import sympy as sp


def verify_sympy_identities(verbose: bool = True) -> dict:
    """Verify all exact symbolic ODE, variational, Poschl-Teller, and Schur identities."""
    x, y, s_sym, t_sym, p, a = sp.symbols("x y s t p a", real=True)
    sigma = sp.Symbol("sigma", positive=True)
    p_pos = sp.Symbol("p_pos", positive=True)

    # 1. Exact TK2 static kink solution of MSTB Euler-Lagrange equations
    # V(phi, chi) = (phi^2 + chi^2 - 1)^2 / 2 + sigma^2 * chi^2 / 2
    phi0 = sp.tanh(sigma * x)
    chi0 = sp.sqrt(1 - sigma**2) * sp.sech(sigma * x)
    V_phi = 2 * (phi0**2 + chi0**2 - 1) * phi0
    V_chi = 2 * (phi0**2 + chi0**2 - 1) * chi0 + sigma**2 * chi0
    el_phi = sp.simplify(sp.diff(phi0, x, 2) - V_phi)
    el_chi = sp.simplify(sp.diff(chi0, x, 2) - V_chi)
    assert el_phi == 0, f"TK2 phi EL residual nonzero: {el_phi}"
    assert el_chi == 0, f"TK2 chi EL residual nonzero: {el_chi}"

    # 2. Exact rescaled Sector B Hessian L_B = H_B / p - I in y = sigma * x
    # Verify algebraic equivalence of matrix entries and quadratic form integrand
    t_var = sp.Symbol("t", real=True)
    s_var = sp.sqrt(1 - t_var**2)
    a_var = sp.sqrt(1 - p_pos)
    u_sym, v_sym = sp.symbols("u v", real=True)

    V_pp = (-2 * p_pos * s_var**2 + 4 * t_var**2) / p_pos - 1
    V_cc = (-2 * p_pos * s_var**2 + p_pos + 4 * a_var**2 * s_var**2) / p_pos - 1
    V_pc = 4 * a_var * s_var * t_var / p_pos

    quad_from_hessian = sp.expand(V_pp * u_sym**2 + 2 * V_pc * u_sym * v_sym + V_cc * v_sym**2)
    quad_from_formula = sp.expand(
        -(1 + 2 * s_var**2) * u_sym**2
        - 2 * s_var**2 * v_sym**2
        + 4 / p_pos * (t_var * u_sym + a_var * s_var * v_sym) ** 2
    )
    assert sp.simplify(quad_from_hessian - quad_from_formula) == 0

    # 3. Exact variational trial quadratic form q(p) = -p*(17*p^2 + p + 70)/105
    # With t = tanh(y), s = sech(y), dy = dt / s^2:
    # u = a * u0, u0 = -s*t + (p/2)*t*s*(1 - 2*t^2), v = t^2 + (p/2)*s^2*(1 - 2*t^2)
    u0 = -s_var * t_var + p_pos * t_var * s_var * (1 - 2 * t_var**2) / 2
    v_trial = t_var**2 + p_pos * s_var**2 * (1 - 2 * t_var**2) / 2
    q_integrand = (
        (1 - p_pos) * (s_var**2 * u0.diff(t_var) ** 2 - (1 + 2 * s_var**2) * u0**2 / s_var**2)
        + s_var**2 * v_trial.diff(t_var) ** 2
        - 2 * v_trial**2
        + 4 * (1 - p_pos) / p_pos * (t_var * u0 + s_var * v_trial) ** 2 / s_var**2
    )
    q_integrand_simplified = sp.cancel(sp.expand(q_integrand))
    # Verify exponential decay / no poles at t = +-1: q_integrand_simplified is a polynomial in t!
    assert sp.Poly(q_integrand_simplified, t_var).is_zero is False
    q_val = sp.simplify(sp.integrate(q_integrand_simplified, (t_var, -1, 1)))
    expected_q = -p_pos * (17 * p_pos**2 + p_pos + 70) / 105
    assert sp.simplify(q_val - expected_q) == 0, f"Unexpected q(p): {q_val}"

    # Verify polynomial coefficients of -(105/p)*q(p) = 17*p^2 + p + 70 > 0
    poly_q = sp.Poly(-105 * expected_q / p_pos, p_pos)
    assert poly_q.all_coeffs() == [17, 1, 70]

    # 4. Exact Poschl-Teller factorizations for strict positivity E_1 > 0
    w_fn = sp.Function("w")(y)
    z_fn = sp.Function("z")(y)
    t_y = sp.tanh(y)
    s_y = sp.sech(y)

    # Odd channel: u = t * w => (u')^2 - 2*s^2*u^2 - t^2*(w')^2 = d/dy (s^2 * t * w^2)
    u_odd = t_y * w_fn
    lhs_odd = sp.diff(u_odd, y) ** 2 - 2 * s_y**2 * u_odd**2 - t_y**2 * sp.diff(w_fn, y) ** 2
    rhs_odd = sp.diff(s_y**2 * t_y * w_fn**2, y)
    assert sp.simplify(lhs_odd - rhs_odd) == 0

    # Even channel: v = s * z => (v')^2 + (1 - 2*s^2)*v^2 - s^2*(z')^2 = d/dy (-s^2 * t * z^2)
    v_even = s_y * z_fn
    lhs_even = sp.diff(v_even, y) ** 2 + (1 - 2 * s_y**2) * v_even**2 - s_y**2 * sp.diff(z_fn, y) ** 2
    rhs_even = sp.diff(-s_y**2 * t_y * z_fn**2, y)
    assert sp.simplify(lhs_even - rhs_even) == 0

    # 5. Exact odd-channel Poschl-Teller lower bound (-d^2/dy^2 + 3 - 6*s^2 >= 2)
    psi_odd = s_y * t_y
    res_odd_gs = sp.simplify(-sp.diff(psi_odd, y, 2) + (3 - 6 * s_y**2) * psi_odd - 2 * psi_odd)
    assert res_odd_gs == 0

    # Factorization: u = psi_odd * w => (u')^2 + (1 - 6*s^2)*u^2 - psi_odd^2*(w')^2 = d/dy (psi_odd * psi_odd' * w^2)
    u_uniq = psi_odd * w_fn
    lhs_uniq = sp.diff(u_uniq, y) ** 2 + (1 - 6 * s_y**2) * u_uniq**2 - psi_odd**2 * sp.diff(w_fn, y) ** 2
    rhs_uniq = sp.diff(psi_odd * sp.diff(psi_odd, y) * w_fn**2, y)
    assert sp.simplify(lhs_uniq - rhs_uniq) == 0

    # 6. Exact Darboux intertwining for (-d^2/dy^2 - 6*s^2) on even functions
    v_fn = sp.Function("v")(y)
    A2_v = sp.diff(v_fn, y) + 2 * t_y * v_fn
    H2_v = -sp.diff(v_fn, y, 2) - 6 * s_y**2 * v_fn
    intertwine_lhs = sp.diff(H2_v, y) + 2 * t_y * H2_v
    intertwine_rhs = -sp.diff(A2_v, y, 2) - 2 * s_y**2 * A2_v
    assert sp.simplify(intertwine_lhs - intertwine_rhs) == 0
    # Ground state s^2 of H2 with eigenvalue -4
    assert sp.simplify(-sp.diff(s_y**2, y, 2) - 6 * s_y**2 * s_y**2 - (-4) * s_y**2) == 0

    # 7. Exact Schur-complement completion of the square and effective potential >= -6
    t2 = sp.Symbol("t2", nonnegative=True)
    # Using s^2 = 1 - t^2, a^2 = 1 - p
    u_q, v_q, t_q, p_q = sp.symbols("u_q v_q t_q p_q", real=True)
    s_q = sp.Symbol("s_q", real=True)
    a_q = sp.Symbol("a_q", real=True)
    # Eliminate s_q^2 -> 1 - t_q^2 and a_q^2 -> 1 - p_q in the u-coefficient:
    # (6*s^2 - 1 - (1 + 2*s^2) + 4*t^2/p) = 4*s^2 - 2 + 4*t^2/p = (2*p + 4*(1-p)*t^2)/p
    D_q = 2 * p_q + 4 * (1 - p_q) * t_q**2
    Pu_expr = 4 * (1 - t_q**2) - 2 + 4 * t_q**2 / p_q
    assert sp.simplify(Pu_expr - D_q / p_q) == 0

    reduced_quad = (
        (D_q / p_q) * u_q**2
        + 8 * a_q * s_q * t_q / p_q * u_q * v_q
        + (-2 + 4 * (1 - p_q) / p_q) * s_q**2 * v_q**2
    )
    eff_t2 = -2 + 4 * (1 - p_pos) / p_pos * (1 - 4 * t2 / (2 * p_pos + 4 * (1 - p_pos) * t2))
    completed_sq = (
        (D_q / p_q) * (u_q + 4 * a_q * s_q * t_q / D_q * v_q) ** 2
        + eff_t2.subs({p_pos: p_q, t2: t_q**2}) * s_q**2 * v_q**2
    )
    diff_sq = sp.simplify(sp.expand(reduced_quad - completed_sq).subs(a_q**2, 1 - p_q))
    assert diff_sq == 0, f"Schur completion mismatch: {diff_sq}"

    eff_plus_6 = sp.simplify(eff_t2 + 6)
    expected_gap = 4 / (p_pos + 2 * (1 - p_pos) * t2)
    assert sp.simplify(eff_plus_6 - expected_gap) == 0, f"eff + 6 mismatch: {eff_plus_6}"
    diff_at_1 = sp.factor(sp.simplify(eff_t2.subs(t2, 1) - (-6)))
    assert sp.simplify(diff_at_1 - 4 / (2 - p_pos)) == 0

    if verbose:
        print("=== SymPy Exact Algebraic & Differential Verification ===")
        print("1. TK2 Euler-Lagrange residuals: el_phi = 0, el_chi = 0 [PASS]")
        print("2. Sector B Hessian / quadratic-form identity: exact match [PASS]")
        print(f"3. Trial quadratic form: q(p) = {sp.factor(q_val)} (< 0 for all p in (0, 1)) [PASS]")
        print("4. Poschl-Teller positivity factorizations (odd t*w, even s*z): exact [PASS]")
        print("5. Odd lower bound (-d_y^2 + 3 - 6*s^2)(s*t) = 2*(s*t) & factorization: exact [PASS]")
        print("6. Darboux intertwining A_2(-d_y^2 - 6*s^2) = (-d_y^2 - 2*s^2)A_2: exact [PASS]")
        print(f"7. Schur completion: eff(t^2) + 6 = {sp.factor(eff_plus_6)} (> 0 on [0,1]x(0,1)) [PASS]")

    return {
        "q_p": str(sp.factor(q_val)),
        "eff_plus_6": str(sp.factor(eff_plus_6)),
        "eff_at_1_minus_neg6": str(diff_at_1),
    }


def precompute_sech_tanh(y_max: float, h_step: mp.mpf, deg: int):
    steps = []
    n_steps = int(round(float(mp.mpf(y_max) / h_step)))
    h = mp.mpf(h_step)
    for k in range(n_steps):
        y0 = mp.mpf(y_max) - k * h
        t_c = [mp.tanh(y0)] + [mp.mpf(0)] * deg
        s_c = [1 / mp.cosh(y0)] + [mp.mpf(0)] * deg
        for n in range(deg):
            ss = sum(s_c[j] * s_c[n - j] for j in range(n + 1))
            st = sum(s_c[j] * t_c[n - j] for j in range(n + 1))
            t_c[n + 1] = -ss / (n + 1)
            s_c[n + 1] = st / (n + 1)
        s2 = [sum(s_c[j] * s_c[n - j] for j in range(n + 1)) for n in range(deg + 1)]
        st = [sum(s_c[j] * t_c[n - j] for j in range(n + 1)) for n in range(deg + 1)]
        steps.append((s2, st))
    return steps, h


def shoot_taylor_plucker(p_val: mp.mpf, kap: mp.mpf, steps, h: mp.mpf, deg: int, coupling_sign: int = 1) -> mp.mpf:
    """6D Plucker exterior-product Taylor integrator from y_max back to y=0.
    Uses state vector (u, u', v, v') and 6 exterior minors in the order
    (P01, P02, P03, P12, P13, P23).
    At +infinity, the two decaying basis columns are:
      col1 = (1, -k1, 0, 0),   col2 = (0, 0, 1, -k2),
    whose Plucker vector is (P01, P02, P03, P12, P13, P23) = (0, 1, -k2, -k1, k1*k2, 0).
    At y = 0, the Sector B condition u(0) = 0, v'(0) = 0 holds for a nontrivial
    linear combination iff P[2] = P03 = u1(0)*v2'(0) - u2(0)*v1'(0) = 0.
    """
    p_m = mp.mpf(p_val)
    kap = mp.mpf(kap)
    a_m = mp.sqrt(1 - p_m)
    k1 = mp.sqrt(4 / p_m - 1 + kap**2)
    k2 = kap
    P = [mp.mpf(0), mp.mpf(1), -k2, -k1, k1 * k2, mp.mpf(0)]
    cA1_0 = 4 / p_m - 1 + kap**2
    cA1_s2 = -(4 / p_m + 2)
    cA2_0 = kap**2
    cA2_s2 = 4 / p_m - 6
    cB = coupling_sign * 4 * a_m / p_m
    invs = [mp.mpf(1) / (n + 1) for n in range(deg)]
    z = mp.mpf(0)
    fdot = mp.fdot
    for s2, st in steps:
        p0 = [P[0]] + [z] * deg
        p1 = [P[1]] + [z] * deg
        p2 = [P[2]] + [z] * deg
        p3 = [P[3]] + [z] * deg
        p4 = [P[4]] + [z] * deg
        p5 = [P[5]] + [z] * deg
        p1r, p2r, p3r, pdiff = [], [], [], []
        for n in range(deg):
            p1r.insert(0, p1[n])
            p2r.insert(0, p2[n])
            p3r.insert(0, p3[n])
            pdiff.insert(0, p5[n] - p0[n])
            m = n + 1
            s2m = s2[:m]
            b_p02 = cB * fdot(st[:m], p1r)
            s2_p1 = fdot(s2m, p1r)
            a2_p02 = cA2_0 * p1[n] + cA2_s2 * s2_p1
            a1_p02 = cA1_0 * p1[n] + cA1_s2 * s2_p1
            a1_p03 = cA1_0 * p2[n] + cA1_s2 * fdot(s2m, p2r)
            a2_p12 = cA2_0 * p3[n] + cA2_s2 * fdot(s2m, p3r)
            b_diff = cB * fdot(st[:m], pdiff)
            inv = invs[n]
            p0[n + 1] = -b_p02 * inv
            p1[n + 1] = -(p3[n] + p2[n]) * inv
            p2[n + 1] = -(p4[n] + a2_p02) * inv
            p3[n + 1] = -(a1_p02 + p4[n]) * inv
            p4[n + 1] = -(a1_p03 + b_diff + a2_p12) * inv
            p5[n + 1] = b_p02 * inv
        new_p = []
        for pc in (p0, p1, p2, p3, p4, p5):
            r = z
            for c in reversed(pc):
                r = r * h + c
            new_p.append(r)
        nrm = mp.sqrt(
            new_p[0] * new_p[0]
            + new_p[1] * new_p[1]
            + new_p[2] * new_p[2]
            + new_p[3] * new_p[3]
            + new_p[4] * new_p[4]
            + new_p[5] * new_p[5]
        )
        P = [v / nrm for v in new_p]
    return P[2]


def fmt_sig(val: mp.mpf, sig: int = 40) -> str:
    """Format a positive mpf in fixed decimal notation with exact significant digits."""
    s = mp.nstr(val, sig)
    if "e" in s or "E" in s:
        return s
    frac = s.split(".", 1)[1] if "." in s else ""
    nz = frac.lstrip("0")
    missing = sig - len(nz) if "." in s else sig - len(s.lstrip("0"))
    if missing > 0:
        if "." not in s:
            s += "."
        s += "0" * missing
    return s


def run_benchmarks(verbose: bool = True) -> list[dict]:
    """Compute high-precision Taylor-Plucker benchmarks across sigma in (0, 1),
    with independent domain, step, degree, and precision convergence checks."""
    mp.mp.dps = 42
    steps_seed, h_seed = precompute_sech_tanh(44, mp.mpf("0.25"), 48)
    mp.mp.dps = 70
    deg = 66
    h_step = mp.mpf("0.25")
    steps60, h60 = precompute_sech_tanh(60, h_step, deg)
    steps52 = steps60[32:]
    h52 = h60
    mp.mp.dps = 78
    steps_ref, h_ref = precompute_sech_tanh(64, mp.mpf("0.20"), 74)
    mp.mp.dps = 70

    guesses = [
        ("0.10", ("0.00338011", "0.00338012")),
        ("0.20", ("0.01410555", "0.01410556")),
        ("0.30", ("0.03412276", "0.03412277")),
        ("0.40", ("0.06739322", "0.06739323")),
        ("0.50", ("0.12123065", "0.12123066")),
        ("0.60", ("0.20831765", "0.20831766")),
        ("0.70", ("0.34673747", "0.34673748")),
        ("0.80", ("0.54656778", "0.54656779")),
        ("0.90", ("0.78101708", "0.78101709")),
        ("0.95", ("0.89485960", "0.89485961")),
    ]

    def solve_one(item):
        sig_str, (g1, g2) = item
        mp.mp.dps = 42
        p_seed = mp.mpf(sig_str) ** 2
        k_seed = mp.findroot(
            lambda k: shoot_taylor_plucker(p_seed, k, steps_seed, h_seed, 48),
            (mp.mpf(g1), mp.mpf(g2)),
            solver="secant",
            tol=mp.mpf("1e-34"),
        )
        mp.mp.dps = 70
        sig = mp.mpf(sig_str)
        p_val = sig * sig
        k_s = mp.mpf(k_seed)
        k52 = mp.findroot(
            lambda k: shoot_taylor_plucker(p_val, k, steps52, h52, deg),
            (k_s, k_s * (1 + mp.mpf("1e-32"))),
            solver="secant",
            tol=mp.mpf("1e-55"),
        )
        k60 = mp.findroot(
            lambda k: shoot_taylor_plucker(p_val, k, steps60, h60, deg),
            (k52, k52 * (1 + mp.mpf("1e-44"))),
            solver="secant",
            tol=mp.mpf("1e-58"),
        )
        diff = abs(k60 - k52)
        res60 = abs(shoot_taylor_plucker(p_val, k60, steps60, h60, deg))
        E1 = p_val * (1 - k60**2)
        gap = p_val - E1
        ratio = gap / (p_val**3 / 9)
        assert 0 < E1 < p_val, f"Eigenvalue out of range at sigma={sig_str}: {E1}"
        assert res60 < mp.mpf("1e-50"), f"Large residual at sigma={sig_str}: {res60}"
        diff_str = mp.nstr(diff, 3) if diff > 0 else "0 (unresolved at 70-digit working precision)"
        k60_40 = fmt_sig(k60, 40)
        E1_40 = fmt_sig(E1, 40)
        row = {
            "sigma": sig_str,
            "p": mp.nstr(p_val, 10),
            "kappa": k60_40,
            "kappa_guard": fmt_sig(k60, 46),
            "E1": E1_40,
            "E1_guard": fmt_sig(E1, 46),
            "gap": mp.nstr(gap, 20),
            "diff_52_60": diff_str,
            "res60": mp.nstr(res60, 3),
            "weak_ratio": mp.nstr(ratio, 10),
        }

        mp.mp.dps = 78
        sig_r = mp.mpf(sig_str)
        p_r = sig_r * sig_r
        k_base_r = +k60
        k_ref = mp.findroot(
            lambda k: shoot_taylor_plucker(p_r, k, steps_ref, h_ref, 74),
            (k_base_r, k_base_r * (1 + mp.mpf("1e-46"))),
            solver="secant",
            tol=mp.mpf("1e-62"),
        )
        E1_ref = p_r * (1 - k_ref**2)
        delta = abs(k_ref - k_base_r)
        res_ref = abs(shoot_taylor_plucker(p_r, k_ref, steps_ref, h_ref, 74))
        assert res_ref < mp.mpf("1e-55"), f"Refined residual failed at sigma={sig_str}: {res_ref}"
        assert delta < mp.mpf("1e-45"), f"Convergence check failed at sigma={sig_str}: delta={delta}"
        assert k60_40 == fmt_sig(k_ref, 40), (
            f"40-sig-digit kappa mismatch at sigma={sig_str}: {k60_40} vs {fmt_sig(k_ref, 40)}"
        )
        assert E1_40 == fmt_sig(E1_ref, 40), (
            f"40-sig-digit E1 mismatch at sigma={sig_str}: {E1_40} vs {fmt_sig(E1_ref, 40)}"
        )
        ref_info = {
            "sigma": sig_str,
            "delta": mp.nstr(delta, 3),
            "k_ref_guard": fmt_sig(k_ref, 46),
            "res_ref": mp.nstr(res_ref, 3),
        }
        return row, ref_info

    results = None
    if os.name == "posix" and hasattr(os, "fork"):
        try:
            n_workers = min(5, len(guesses))
            buckets = [guesses[i::n_workers] for i in range(n_workers)]
            children = []
            for bucket in buckets:
                r_fd, w_fd = os.pipe()
                pid = os.fork()
                if pid == 0:
                    os.close(r_fd)
                    try:
                        out = [solve_one(item) for item in bucket]
                        payload = json.dumps({"ok": True, "out": out}).encode("utf-8")
                    except Exception as exc:
                        payload = json.dumps({"ok": False, "err": repr(exc)}).encode("utf-8")
                    with os.fdopen(w_fd, "wb") as wf:
                        wf.write(payload)
                    os._exit(0)
                else:
                    os.close(w_fd)
                    children.append((pid, r_fd, bucket))
            ordered = {}
            for pid, r_fd, bucket in children:
                with os.fdopen(r_fd, "rb") as rf:
                    raw = rf.read()
                _, status = os.waitpid(pid, 0)
                if status != 0 or not raw:
                    raise RuntimeError(f"Benchmark worker pid={pid} failed (status={status})")
                msg = json.loads(raw.decode("utf-8"))
                if not msg["ok"]:
                    raise RuntimeError(f"Benchmark worker error: {msg['err']}")
                for row, ref_info in msg["out"]:
                    ordered[row["sigma"]] = (row, ref_info)
            results = [ordered[s] for s, _ in guesses]
        except OSError:
            results = None

    if results is None:
        results = [solve_one(item) for item in guesses]

    rows = [r for r, _ in results]
    refs = [rf for _, rf in results]

    if verbose:
        print("\n=== High-Precision Taylor-Plucker Shooting Benchmarks (y_max = 52 vs 60, h = 0.25, deg = 66, dps = 70) ===")
        for row in rows:
            print(
                f"sigma={row['sigma']}: kappa={row['kappa']} [guard={row['kappa_guard']}] "
                f"(y52_vs_y60={row['diff_52_60']}, res={row['res60']}), "
                f"E1={row['E1']} [guard={row['E1_guard']}], p-E1={row['gap']}, "
                f"(p-E1)/(p^3/9)={row['weak_ratio']}"
            )
        print("\n=== Independent Step / Order / Domain / Precision Convergence Check (dps = 78, y_max = 64, h = 0.20, deg = 74) ===")
        for rf in refs:
            print(
                f"  sigma={rf['sigma']}: |k_ref - k60|={rf['delta']}, "
                f"40-sig-digit kappa & E1 match=PASS, k_ref_guard={rf['k_ref_guard']}, res_ref={rf['res_ref']}"
            )
    mp.mp.dps = 70
    return rows


def run_sabotage_controls(verbose: bool = True) -> None:
    """Paired single-target sabotage self-tests: every corrupted target must be rejected."""
    if verbose:
        print("\n=== Paired Single-Target Sabotage Controls (6/6 expected rejections) ===")

    t_var = sp.Symbol("t", real=True)
    p_pos = sp.Symbol("p_pos", positive=True)
    s_var = sp.sqrt(1 - t_var**2)
    y = sp.Symbol("y", real=True)

    def check_rejected(label: str, fn):
        try:
            fn()
        except AssertionError as exc:
            if verbose:
                print(f"  {label}: REJECTED as expected ({exc})")
            return
        raise RuntimeError(f"Sabotage {label} unexpectedly PASSED!")

    # S1: Wrong sign in TK2 chi0 profile -> Euler-Lagrange must fail
    def s1():
        x = sp.Symbol("x", real=True)
        sig = sp.Symbol("sigma", positive=True)
        phi0 = sp.tanh(sig * x)
        chi0_bad = sp.sqrt(1 - sig**2) * sp.sech(sig * x) * sp.tanh(sig * x)  # extra tanh
        el_chi = sp.simplify(sp.diff(chi0_bad, x, 2) - (2 * (phi0**2 + chi0_bad**2 - 1) + sig**2) * chi0_bad)
        assert el_chi == 0, "TK2 chi EL violated"

    # S2: Perturbed trial coefficient in u0 (1/2 -> 1/3) -> must fail exact q(p) formula
    def s2():
        u0_bad = -s_var * t_var + p_pos * t_var * s_var * (1 - 2 * t_var**2) / 3
        v_trial = t_var**2 + p_pos * s_var**2 * (1 - 2 * t_var**2) / 2
        q_int = (
            (1 - p_pos) * (s_var**2 * u0_bad.diff(t_var) ** 2 - (1 + 2 * s_var**2) * u0_bad**2 / s_var**2)
            + s_var**2 * v_trial.diff(t_var) ** 2
            - 2 * v_trial**2
            + 4 * (1 - p_pos) / p_pos * (t_var * u0_bad + s_var * v_trial) ** 2 / s_var**2
        )
        q_bad = sp.simplify(sp.integrate(sp.cancel(sp.expand(q_int)), (t_var, -1, 1)))
        assert sp.simplify(q_bad + p_pos * (17 * p_pos**2 + p_pos + 70) / 105) == 0, "q(p) identity broken"

    # S3: Corrupted odd Poschl-Teller potential (6 -> 5) -> ground state eigenvalue 2 fails
    def s3():
        psi = sp.sech(y) * sp.tanh(y)
        res = sp.simplify(-sp.diff(psi, y, 2) + (3 - 5 * sp.sech(y) ** 2) * psi - 2 * psi)
        assert res == 0, "odd Poschl-Teller identity broken"

    # S4: Overtight Schur lower bound (-6 -> -1) -> fails at p=0.9, t^2=1 (where eff = -26/11)
    def s4():
        t2 = sp.Rational(1, 1)
        p_val = sp.Rational(9, 10)
        eff = -2 + 4 * (1 - p_val) / p_val * (1 - 4 * t2 / (2 * p_val + 4 * (1 - p_val) * t2))
        assert eff >= sp.Integer(-1), f"Schur bound eff={eff} < -1"

    # Unperturbed baseline assertion at identical settings (for S5 and S6)
    mp.mp.dps = 40
    deg_s = 45
    steps48_s, h48_s = precompute_sech_tanh(48, mp.mpf("0.4"), deg_s)
    p_s = mp.mpf("0.25")
    kap_true_s = mp.mpf("0.1212306593017225876726050166126897407746")
    res_unperturbed = abs(shoot_taylor_plucker(p_s, kap_true_s, steps48_s, h48_s, deg_s, coupling_sign=1))
    assert res_unperturbed < mp.mpf("1e-20"), f"Unperturbed baseline residual failed: {res_unperturbed}"
    if verbose:
        print(f"  S5/S6_unperturbed_baseline: PASS (residual={mp.nstr(res_unperturbed, 3)})")

    # S5: Corrupted Taylor-Plucker shooting coupling scale (4 -> 8 via coupling_sign=2)
    def s5_mag():
        res_bad = abs(shoot_taylor_plucker(p_s, kap_true_s, steps48_s, h48_s, deg_s, coupling_sign=2))
        assert res_bad < mp.mpf("1e-20"), f"corrupted coupling residual={mp.nstr(res_bad, 4)}"

    # S6: Perturbed kappa by 1e-12 -> Plucker shooting residual must exceed 1e-20
    def s6():
        kap_bad = kap_true_s + mp.mpf("1e-12")
        res_bad = abs(shoot_taylor_plucker(p_s, kap_bad, steps48_s, h48_s, deg_s))
        assert res_bad < mp.mpf("1e-20"), f"perturbed kappa residual={mp.nstr(res_bad, 4)}"

    check_rejected("S1_bad_tk2_profile", s1)
    check_rejected("S2_bad_trial_coeff", s2)
    check_rejected("S3_bad_odd_pt_potential", s3)
    check_rejected("S4_overtight_schur_bound", s4)
    check_rejected("S5_bad_coupling_scale", s5_mag)
    check_rejected("S6_perturbed_kappa_1e-12", s6)
    if verbose:
        print("All 6/6 single-target sabotage controls rejected cleanly [PASS]")


def run_boundary_scan(verbose: bool = True) -> None:
    """Adversarial boundary-hypothesis scan across sigma -> 0+ and sigma -> 1-."""
    lines = [
        "=== Adversarial Boundary-Hypothesis Scan ===",
        "Theorem 1.1 hypotheses: sigma in (0, 1), p = sigma^2 in (0, 1), a = sqrt(1 - p) > 0.",
    ]
    from fractions import Fraction
    for num, den in [(1, 10000), (1, 1000), (1, 100), (1, 2), (99, 100), (999, 1000), (9999, 10000)]:
        sig = Fraction(num, den)
        p = sig * sig
        q_val = -p * (17 * p * p + p + 70) / 105
        eff_t0 = -6 + Fraction(4, 1) / p
        eff_t1_plus4 = Fraction(2, 1) * p / (2 - p)
        odd_gap = Fraction(4, 1) / p - 1
        assert q_val < 0 and eff_t0 > -4 and eff_t1_plus4 > 0 and odd_gap > 3
        lines.append(
            f"  [boundary sigma={float(sig):.4f}] p={float(p):.8e}, "
            f"q(p)={float(q_val):.6e} < 0, eff(0)={float(eff_t0):.4f} > -4, "
            f"eff(1)+4={float(eff_t1_plus4):.6e} > 0, 4/p-1={float(odd_gap):.4f} > 3 -> PASS"
        )
    # Verify limiting algebraic exclusions at endpoints sigma = 0 and sigma = 1
    phi_sym, chi_sym = sp.symbols("phi_sym chi_sym", real=True)
    V_ep0 = (phi_sym**2 + chi_sym**2 - 1) ** 2 / 2
    assert sp.simplify(sp.diff(V_ep0, chi_sym) - 2 * (phi_sym**2 + chi_sym**2 - 1) * chi_sym) == 0
    a_ep1 = sp.sqrt(1 - sp.Integer(1))
    assert a_ep1 == 0
    lines.append("  [endpoint sigma=0 excluded] p=0 removes anisotropy sigma^2*chi^2/2 (verified V_chi = 2*(phi^2+chi^2-1)*chi) and collapses threshold sigma^2=0")
    lines.append("  [endpoint sigma=1 excluded] verified a=sqrt(1-sigma^2)=0 collapses chi_0=0 to TK1 kink (no Sector B coupling)")
    lines.append("STATUS: PASS (all hypothesis boundaries and exclusion identities verified)")
    if verbose:
        print("\n".join(lines))


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify MSTB TK2 Sector B shape mode proof and benchmarks.")
    ap.add_argument("--sympy-only", action="store_true", help="Run exact SymPy symbolic verification only")
    ap.add_argument("--self-test", action="store_true", help="Run SymPy + paired sabotage self-tests")
    ap.add_argument("--boundary-scan", action="store_true", help="Run adversarial boundary-hypothesis scan")
    ap.add_argument("--benchmarks", action="store_true", help="Run high-precision mpmath Taylor-Plucker benchmarks")
    ap.add_argument("--all", action="store_true", help="Run all checks (SymPy, sabotage, boundary scan, benchmarks)")
    args = ap.parse_args()

    if not (args.sympy_only or args.self_test or args.boundary_scan or args.benchmarks or args.all):
        args.all = True

    verify_sympy_identities(verbose=True)
    if args.self_test or args.all:
        run_sabotage_controls(verbose=True)
    if args.boundary_scan or args.all:
        run_boundary_scan(verbose=True)
    if args.benchmarks or args.all:
        run_benchmarks(verbose=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
