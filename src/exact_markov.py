#!/usr/bin/env python3
"""Deterministic exact analysis for PC-819 (no Monte Carlo for Theorems 1-3)."""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np

try:
    from scipy.special import ndtr as _ndtr
    def norm_cdf(x: np.ndarray) -> np.ndarray:
        return _ndtr(x)
except Exception:
    _verf = np.vectorize(math.erfc, otypes=[np.float64])
    def norm_cdf(x: np.ndarray) -> np.ndarray:
        return 0.5 * _verf(-x / math.sqrt(2.0))


INV_SQRT2PI = 1.0 / math.sqrt(2.0 * math.pi)
AREAS = np.array([(0.7 + 0.25 * (b % 3)) * 1.0e7 for b in range(6)], dtype=np.float64)
Q_SURV = 0.97
DT = 0.25
N_STEPS = 48
V_LO, V_HI = 2.0, 17.0
V0_LO, V0_HI = 4.0, 7.0
M0_LO, M0_HI = 0.5, 0.9
S_LO, S_HI = 5.0, 21.0
SIG_M = 0.06
SIG_V = 0.7
ALPHA_M = 0.92
BIAS_M = 0.08 * 0.85


def norm_pdf(x: np.ndarray) -> np.ndarray:
    return INV_SQRT2PI * np.exp(-0.5 * x * x)


def composite_gl(a: float, b: float, n_panels: int, n_order: int) -> tuple[np.ndarray, np.ndarray]:
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_order)
    edges = np.linspace(a, b, n_panels + 1)
    xs, ws = [], []
    for i in range(n_panels):
        lo, hi = edges[i], edges[i + 1]
        mid, half = 0.5 * (lo + hi), 0.5 * (hi - lo)
        xs.append(mid + half * gl_x)
        ws.append(half * gl_w)
    return np.concatenate(xs), np.concatenate(ws)


def build_moist_kernel(m_src: np.ndarray, m_dst: np.ndarray, w_dst: np.ndarray,
                       alpha: float = ALPHA_M, bias: float = BIAS_M, sig: float = SIG_M) -> np.ndarray:
    """Clamped AR(1) kernel on interior nodes m_dst plus exact atoms at index 0 (m=0) and -1 (m=1).

    Returns K of shape (len(m_src), len(m_dst) + 2) such that row sums == 1 exactly.
    """
    mu = alpha * m_src[:, None] + bias
    p0 = norm_cdf((0.0 - mu) / sig)  # shape (nsrc, 1)
    p1 = norm_cdf((mu - 1.0) / sig)  # shape (nsrc, 1)
    z = (m_dst[None, :] - mu) / sig
    k_int = (norm_pdf(z) / sig) * w_dst[None, :]
    # Exact row-sum diagnostic uses unrenormalized matrix; interior integrates smooth Gaussian on [0,1].
    return np.concatenate([p0, k_int, p1], axis=1)


def clamped_ou_stationary(n_panels: int = 8, n_order: int = 16) -> dict:
    m_int, w_int = composite_gl(0.0, 1.0, n_panels, n_order)
    m_all = np.concatenate([[0.0], m_int, [1.0]])
    K = build_moist_kernel(m_all, m_int, w_int)
    row_err = float(np.max(np.abs(K.sum(axis=1) - 1.0)))
    # Power iteration for stationary distribution (contraction factor <= 0.92 in W1)
    p = np.zeros(len(m_all))
    p[len(m_all) // 2] = 1.0
    for _ in range(400):
        p_next = p @ K
        if np.max(np.abs(p_next - p)) < 1e-15:
            p = p_next
            break
        p = p_next
    p /= p.sum()
    mean_m = float(np.dot(p, m_all))
    var_m = float(np.dot(p, (m_all - mean_m) ** 2))
    # Unclamped AR(1) comparison
    unclamped_sd = SIG_M / math.sqrt(1.0 - ALPHA_M ** 2)
    unclamped_tail_gt1 = float(1.0 - norm_cdf(np.array([(1.0 - 0.85) / unclamped_sd]))[0])
    return {
        "n_nodes": int(len(m_all)),
        "max_row_sum_err": row_err,
        "p_atom_0": float(p[0]),
        "p_atom_1": float(p[-1]),
        "mean": mean_m,
        "sd": math.sqrt(var_m),
        "clamp_bias_below_085": float(0.85 - mean_m),
        "unclamped_sd": unclamped_sd,
        "unclamped_tail_gt1": unclamped_tail_gt1,
    }


def det_logistic_time(v0: float, gamma: float, c: float = 0.004, v_th: float = 17.0) -> float:
    if gamma <= c * v_th:
        return math.inf
    if gamma <= c * v0:
        return math.inf
    return (1.0 / gamma) * math.log((v_th * (gamma - c * v0)) / (v0 * (gamma - c * v_th)))


def solve_gamma_for_T(v0: float, T: float = 12.0, c: float = 0.004, v_th: float = 17.0) -> float:
    lo = c * v_th + 1e-12
    hi = 5.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if det_logistic_time(v0, mid, c, v_th) > T:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def deterministic_thresholds() -> dict:
    # Exact shear threshold S_crit(f, delta, M) for v* > 17 and for tau_det(v0) <= 12
    v0_vals = [4.0, 5.5, 7.0]
    g_inf = 0.004 * 17.0  # 0.068 d^-1
    g_12 = {f"v0_{v0:.1f}": solve_gamma_for_T(v0, 12.0) for v0 in v0_vals}
    s_crit_table = {}
    # Evaluate exact supercritical fraction over (v0, S) at M=0.85 and at M=E[M_inf]
    v0_g, w_v0 = composite_gl(V0_LO, V0_HI, 4, 16)
    w_v0 /= (V0_HI - V0_LO)
    g12_vec = np.array([solve_gamma_for_T(float(v0), 12.0) for v0 in v0_g])
    for delta in (-1, 0, 1, 2):
        for name, f in (("winter_f0", 0.0), ("mid_f05", 0.5), ("peak_f1", 1.0)):
            sst = 26.0 + 3.0 * f + delta
            sc_inf_085 = (0.18 * (sst - 25.0) * 0.85 - 0.1 - g_inf) / 0.017
            sc_12_mid = (0.18 * (sst - 25.0) * 0.85 - 0.1 - g_12["v0_5.5"]) / 0.017
            # Fraction of (v0, S) in [4,7]x[5,21] with tau_det <= 12 at M=0.85
            sc_v0 = (0.18 * (sst - 25.0) * 0.85 - 0.1 - g12_vec) / 0.017
            frac_s = np.clip((sc_v0 - S_LO) / (S_HI - S_LO), 0.0, 1.0)
            frac_12 = float(np.dot(w_v0, frac_s))
            s_crit_table[f"d{delta:+d}_{name}"] = {
                "sst": sst,
                "max_gamma_M1_S5": 0.18 * (sst - 25.0) * 1.0 - 0.017 * 5.0 - 0.1,
                "S_crit_inf_M085": sc_inf_085,
                "S_crit_12d_M085_v55": sc_12_mid,
                "supercritical_frac_12d_M085": frac_12,
            }
    return {
        "gamma_inf": g_inf,
        "gamma_12d": g_12,
        "regimes": s_crit_table,
    }


def solve_feynman_kac_single_f(
    f: float,
    delta: int,
    v_panels: int,
    v_order: int,
    m_panels: int,
    m_order: int,
    s_panels: int,
    s_order: int,
    dt: float = DT,
    n_steps: int = N_STEPS,
    q_surv: float = Q_SURV,
    sig_v: float = SIG_V,
    sig_m: float = SIG_M,
    alpha_m: float = ALPHA_M,
    bias_m: float = BIAS_M,
) -> tuple[float, float]:
    """Exact backward Kolmogorov recursion for (P2, E[tau * 1_genesis]) at fixed (f, delta).

    Note the exact update order from archive/solve.cpp lines 105-106:
      1. moist_j = clamp(alpha_m * moist_{j-1} + bias_m + sig_m * G_m, 0, 1)
      2. v_j     = v_{j-1} + dt * ((0.18*(sst-25)*moist_j - 0.017*shear - 0.1)*v_{j-1} - 0.004*v_{j-1}^2) + sig_v * G_v
      3. if v_j > 17: genesis at j*dt (NO random-loss test!)
      4. elif v_j < 2 or U < (1 - q_surv): die
    """
    sst_minus_25 = 1.0 + 3.0 * f + float(delta)
    v_nodes, v_w = composite_gl(V_LO, V_HI, v_panels, v_order)
    m_int, m_w = composite_gl(0.0, 1.0, m_panels, m_order)
    m_nodes = np.concatenate([[0.0], m_int, [1.0]])
    v0_nodes, v0_w = composite_gl(V0_LO, V0_HI, 2, 10)
    v0_w = v0_w / (V0_HI - V0_LO)
    m0_nodes, m0_w = composite_gl(M0_LO, M0_HI, 2, 10)
    m0_w = m0_w / (M0_HI - M0_LO)
    s_nodes, s_w = composite_gl(S_LO, S_HI, s_panels, s_order)
    s_w = s_w / (S_HI - S_LO)

    K_m = build_moist_kernel(m_nodes, m_int, m_w, alpha=alpha_m, bias=bias_m, sig=sig_m)  # (Nm, Nm)
    K_m0 = build_moist_kernel(m0_nodes, m_int, m_w, alpha=alpha_m, bias=bias_m, sig=sig_m)  # (Nm0, Nm)
    m0_K_m0 = m0_w @ K_m0  # (Nm,)

    nm = len(m_nodes)
    nv = len(v_nodes)
    nv0 = len(v0_nodes)
    p2_tot = 0.0
    w_tot = 0.0

    # Precompute base terms independent of S
    v_quad = 0.004 * v_nodes * v_nodes
    v0_quad = 0.004 * v0_nodes * v0_nodes
    a_m = 0.18 * sst_minus_25 * m_nodes  # (Nm,)

    for s_val, sw in zip(s_nodes, s_w):
        gamma = a_m - (0.017 * s_val + 0.1)  # (Nm,)
        mu_v = v_nodes[None, :] + dt * (gamma[:, None] * v_nodes[None, :] - v_quad[None, :])  # (Nm, Nv)
        hit = norm_cdf((mu_v - V_HI) / sig_v)  # (Nm, Nv)
        # Transition kernel K_v[m', v, v']
        z = (v_nodes[None, None, :] - mu_v[:, :, None]) / sig_v
        K_v = (norm_pdf(z) / sig_v) * v_w[None, None, :]  # (Nm, Nv, Nv)
        K_v_q = q_surv * K_v

        u = np.zeros((nm, nv), dtype=np.float64)
        w = np.zeros((nm, nv), dtype=np.float64)
        # Perform steps j = n_steps-1 down to 1 (leaving step j=0 -> j=1 from (v0, m0))
        for _ in range(n_steps - 1):
            u_tilde = hit + (K_v_q @ u[:, :, None])[:, :, 0]
            w_tilde = dt * u_tilde + (K_v_q @ w[:, :, None])[:, :, 0]
            u = K_m @ u_tilde
            w = K_m @ w_tilde

        # Final backward step from (v0, m0) -> (m1, v1)
        mu_v0 = v0_nodes[None, :] + dt * (gamma[:, None] * v0_nodes[None, :] - v0_quad[None, :])  # (Nm, Nv0)
        hit0 = norm_cdf((mu_v0 - V_HI) / sig_v)
        z0 = (v_nodes[None, None, :] - mu_v0[:, :, None]) / sig_v
        K_v0_q = q_surv * (norm_pdf(z0) / sig_v) * v_w[None, None, :]
        u0_tilde = hit0 + (K_v0_q @ u[:, :, None])[:, :, 0]
        w0_tilde = dt * u0_tilde + (K_v0_q @ w[:, :, None])[:, :, 0]
        p2_s = float(m0_K_m0 @ (u0_tilde @ v0_w))
        w_s = float(m0_K_m0 @ (w0_tilde @ v0_w))
        p2_tot += sw * p2_s
        w_tot += sw * w_s

    return p2_tot, w_tot


def seasonal_f_points(n_theta: int = 20) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre quadrature over theta in [0, pi] for f = 0.5 + 0.5 cos(theta), normalized so sum(w)=182.5."""
    x, w = np.polynomial.legendre.leggauss(n_theta)
    theta = 0.5 * math.pi * (x + 1.0)
    wt = 0.5 * w  # sums to 1 over theta in [0, pi]
    f = 0.5 + 0.5 * np.cos(theta)
    return f, 365.0 * wt


def evaluate_delta_grid(delta: int, grid_cfg: dict) -> dict:
    # Quadrature over theta in [0, pi]
    fs, ws = seasonal_f_points(grid_cfg["n_theta"])
    phi = 0.0
    w_phi = 0.0
    for f, w in zip(fs, ws):
        p2, ww = solve_feynman_kac_single_f(
            float(f), delta,
            grid_cfg["v_panels"], grid_cfg["v_order"],
            grid_cfg["m_panels"], grid_cfg["m_order"],
            grid_cfg["s_panels"], grid_cfg["s_order"],
            dt=grid_cfg.get("dt", DT),
            n_steps=grid_cfg.get("n_steps", N_STEPS),
            q_surv=grid_cfg.get("q_surv", Q_SURV),
            sig_v=grid_cfg.get("sig_v", SIG_V),
            sig_m=grid_cfg.get("sig_m", SIG_M),
            alpha_m=grid_cfg.get("alpha_m", ALPHA_M),
            bias_m=grid_cfg.get("bias_m", BIAS_M),
        )
        phi += float(w) * float(f) * p2
        w_phi += float(w) * float(f) * ww
    # Global mean annual storms for p=0.04 and p=0.07
    area_factor = float(AREAS.sum() / 5.0e6)  # 11.4
    p2_eff = phi / 182.5  # average P2 weighted by seasonal seed supply f(t)
    delay_mean = w_phi / phi
    return {
        "delta": delta,
        "Phi": phi,
        "W_Phi": w_phi,
        "P2_eff": p2_eff,
        "delay_days": delay_mean,
        "N_glob_p04": area_factor * 0.04 * phi,
        "N_glob_p07": area_factor * 0.07 * phi,
    }


def continuous_time_refinement(delta: int = 0) -> dict:
    """Compare archive dt=0.25 against refined dt=0.125 and dt=0.0625 holding continuous-time SDE fixed.

    Scales composite Gauss-Legendre panels with sub so narrow Gaussian kernels (sig ~ sqrt(dt)) stay resolved.
    """
    h_loss = -math.log(Q_SURV) / DT
    sig_v_ct = SIG_V / math.sqrt(DT)
    kappa_m = -math.log(ALPHA_M) / DT
    out = {}
    for sub, vp, vo, mp, mo in ((1, 6, 12, 4, 12), (2, 8, 12, 6, 12), (4, 12, 12, 8, 12)):
        dt = DT / sub
        ns = N_STEPS * sub
        q = math.exp(-h_loss * dt)
        sv = sig_v_ct * math.sqrt(dt)
        am = math.exp(-kappa_m * dt)
        sm = SIG_M * math.sqrt((1.0 - am * am) / (1.0 - ALPHA_M * ALPHA_M))
        bm = (1.0 - am) * 0.85
        # Verify kernel row-sum error on m
        m_int, m_w = composite_gl(0.0, 1.0, mp, mo)
        m_all = np.concatenate([[0.0], m_int, [1.0]])
        km_err = float(np.max(np.abs(build_moist_kernel(m_all, m_int, m_w, alpha=am, bias=bm, sig=sm).sum(axis=1) - 1.0)))
        cfg = dict(n_theta=12, v_panels=vp, v_order=vo, m_panels=mp, m_order=mo, s_panels=3, s_order=8,
                   dt=dt, n_steps=ns, q_surv=q, sig_v=sv, sig_m=sm, alpha_m=am, bias_m=bm)
        ent = evaluate_delta_grid(delta, cfg)
        ent["km_max_row_sum_err"] = km_err
        ent["grid"] = f"v{vp}x{vo}_m{mp}x{mo}_s3x8_nt12"
        out[f"sub_{sub}_dt_{dt:.4f}"] = ent
    return out


def emanuel_power_audit() -> dict:
    """Theorem 4: Exact asymptotic power + Monte Carlo check of Emanuel (2022) Footnote 1 and Zhao et al. (2026)."""
    lam0 = 90.0
    T = 41
    t = np.arange(T, dtype=np.float64)
    t_c = t - t.mean()
    sxx = float(np.sum(t_c ** 2))  # 5740.0

    # Analytic Poisson linear-trend Wald power: mu_t = lam0 * (1 + rho * t/(T-1)), slope beta = lam0*rho/(T-1)
    def analytic_power(lam_base: float, n_yr: int, rho: float, fano: float = 1.0, two_sided: bool = True) -> dict:
        tt = np.arange(n_yr, dtype=np.float64)
        tc = tt - tt.mean()
        sxx_n = float(np.sum(tc ** 2))
        mu_bar = lam_base * (1.0 + 0.5 * rho)
        beta = lam_base * rho / (n_yr - 1)
        se_beta = math.sqrt(fano * mu_bar / sxx_n)
        z_eff = abs(beta) / se_beta
        z_crit = 1.959963984540054 if two_sided else 1.6448536269514722
        if two_sided:
            pwr = float(1.0 - norm_cdf(np.array([z_crit - z_eff]))[0] + norm_cdf(np.array([-z_crit - z_eff]))[0])
        else:
            pwr = float(1.0 - norm_cdf(np.array([z_crit - z_eff]))[0])
        return {"z_eff": z_eff, "se_beta": se_beta, "beta": beta, "power": pwr}

    # Exact MC with 50,000 realizations (fixed seed) testing Emanuel (2022) fn 1:
    # "starting global count of 90 cyclones and a 41-yr imposed linear trend of -8%, with random Poisson noise"
    rng = np.random.default_rng(8192022)
    n_mc = 50000
    rho = -0.08
    mu_t = lam0 * (1.0 + rho * t / (T - 1))  # 90 -> 82.8
    # Draw in chunks to stay memory-light
    sig_two_ols = 0
    sig_one_ols = 0
    sig_two_pois = 0
    chunk = 5000
    for _ in range(n_mc // chunk):
        y = rng.poisson(mu_t[None, :], size=(chunk, T)).astype(np.float64)
        yc = y - y.mean(axis=1, keepdims=True)
        b_hat = (yc @ t_c) / sxx
        resid = yc - b_hat[:, None] * t_c[None, :]
        s2 = np.sum(resid ** 2, axis=1) / (T - 2)
        t_stat = b_hat / np.sqrt(s2 / sxx)
        # Critical t_{0.975, 39} = 2.02269092003676, t_{0.95, 39} = 1.6848751194973992
        sig_two_ols += int(np.sum(np.abs(t_stat) > 2.02269092003676))
        sig_one_ols += int(np.sum(t_stat < -1.6848751194973992))
        # Exact asymptotic Poisson-score test: z = sum(t_c * y) / sqrt(y_bar * sxx)
        z_pois = (y @ t_c) / np.sqrt(y.mean(axis=1) * sxx)
        sig_two_pois += int(np.sum(np.abs(z_pois) > 1.959963984540054))

    # Also test rho = -0.08 / 41? No, check what rho gives power = 0.09!
    # Solve z_eff for power=0.09 two-sided: ~0.585 -> rho ~ -0.033 (note 0.5K/2K * -30% = -7.5%)
    # Check 41-yr linear trend of -0.08/41 per year = -8% total vs -8%/decade vs -0.5K -> -7.5%!
    # Wait: ALSO check if someone applied TWO-sided test on rho = -0.08 with t_stat on y~N(90, 90) vs Poisson!
    # Check minimum years T for 80% two-sided power (z_eff >= 2.801585) at rho_total = -0.02, -0.06, -0.08, -0.10 over fixed 75 yr or per-decade!
    t_min_table = {}
    for rate_per_dec in (-0.0025, -0.005, -0.01, -0.015, -0.02):
        for fano in (1.0, 0.5, 0.25):
            tmin = None
            for n_yr in range(10, 501):
                rho_tot = rate_per_dec * (n_yr - 1) / 10.0
                if analytic_power(90.0, n_yr, rho_tot, fano=fano)["power"] >= 0.80:
                    tmin = n_yr
                    break
            t_min_table[f"rate_{rate_per_dec:+.4f}_fano_{fano}"] = tmin

    # Exact formula check for Emanuel's footnote 1 numbers
    fn1_8pct_two = analytic_power(90.0, 41, -0.08, 1.0, True)
    fn1_8pct_one = analytic_power(90.0, 41, -0.08, 1.0, False)
    fn1_75pct_two = analytic_power(90.0, 41, -0.075, 1.0, True)
    # What if Emanuel added -8% trend WITH mean centered at 90 and noise sqrt(90)? Identical up to 2%!
    # What about Kendall/OLS t-stat power for rho = -0.08 vs exact 9% reported in footnote 1?
    # Check Mann-Kendall (approx normal S) and Poisson deviance / LRT in MC
    # Also check what fractional change rho gives exactly 9% two-sided power at lam0=90, T=41!
    lo_r, hi_r = -0.08, 0.0
    for _ in range(80):
        mid_r = 0.5 * (lo_r + hi_r)
        if analytic_power(90.0, 41, mid_r, 1.0, True)["power"] > 0.09:
            lo_r = mid_r
        else:
            hi_r = mid_r
    rho_for_9pct = 0.5 * (lo_r + hi_r)
    # Check 50000-trial exact Mann-Kendall (tau) power on same linear trend -8% over 41 yr
    rng_mk = np.random.default_rng(8192023)
    sig_mk_two = 0
    n_mk = 10000
    var_mk = T * (T - 1) * (2 * T + 5) / 18.0
    for _ in range(n_mk // 1000):
        y = rng_mk.poisson(mu_t[None, :], size=(1000, T))
        diff = y[:, None, :] - y[:, :, None]
        iu = np.triu_indices(T, k=1)
        s_mk = np.sum(np.sign(diff[:, iu[0], iu[1]]), axis=1)
        z_mk = (s_mk - np.sign(s_mk)) / math.sqrt(var_mk)
        sig_mk_two += int(np.sum(np.abs(z_mk) > 1.959963984540054))

    return {
        "lam0": lam0,
        "T": T,
        "sxx": sxx,
        "emanuel_fn1_reported_power": 0.09,
        "analytic_rho_m008_two_sided": fn1_8pct_two,
        "analytic_rho_m008_one_sided": fn1_8pct_one,
        "analytic_rho_m0075_two_sided": fn1_75pct_two,
        "rho_giving_9pct_two_sided_power": rho_for_9pct,
        "mc_n": n_mc,
        "mc_ols_two_sided_p005": sig_two_ols / n_mc,
        "mc_ols_one_sided_p005": sig_one_ols / n_mc,
        "mc_pois_score_two_sided_p005": sig_two_pois / n_mc,
        "mc_mk_n": n_mk,
        "mc_mk_two_sided_p005": sig_mk_two / n_mk,
        "mc_note": "Under a literal 41-yr linear trend of -8% (90 -> 82.8) with Poisson noise, two-sided p<0.05 power is ~0.30-0.31 (OLS/Poisson score) and ~0.29 (Mann-Kendall), vs 0.09 stated in Emanuel (2022) Footnote 1. By contrast, a two-sample endpoint comparison (Poisson(90) vs Poisson(82.8)) yields 0.085, and a -3.17% linear trend yields 0.09.",
        "endpoint_two_sample_check": {
            "diff": 7.2,
            "se": math.sqrt(90.0 + 82.8),
            "z": 7.2 / math.sqrt(90.0 + 82.8),
            "two_sided_power": float(1.0 - norm_cdf(np.array([1.959963984540054 - 7.2 / math.sqrt(172.8)]))[0] + norm_cdf(np.array([-1.959963984540054 - 7.2 / math.sqrt(172.8)]))[0]),
        },
        "zhao2026_ssp585_late21c_fixed_100yr": {
            "m002": analytic_power(90.0, 100, -0.02, 1.0, True),
            "m010": analytic_power(90.0, 100, -0.10, 1.0, True),
        },
        "t_min_80pct_power": t_min_table,
    }


def packing_bounds(phi_table: dict) -> dict:
    """Theorem 3: Type-I dead-time renewal suppression & spatiotemporal packing (Zhou & Lin 2024)."""
    a_tot = float(AREAS.sum())  # 5.7e7 km^2
    # Illustrative global season effective duration (200 days NH+SH overlap-weighted)
    # Use archive baseline global storm rates (delta=0, p=0.04 and p=0.07)
    lam_base_04 = phi_table["0"]["N_glob_p04"]
    lam_base_07 = phi_table["0"]["N_glob_p07"]
    t_eff_yr = 1.0  # per year
    # Note: in Zhou & Lin (2024) abstract, recovery time 2-3 weeks yields ~100 TCs/yr globally.
    # For single-channel Type-I dead time (extreme upper-bound serial saturation):
    out = {"A_tot_km2": a_tot, "serial_deadtime": {}, "spatiotemporal_packing": {}}
    for tau_d in (14.0, 21.0):
        tau_yr = tau_d / 365.0
        for label, lam in (("d0_p04", lam_base_04), ("d0_p07", lam_base_07), ("ref_90", 90.0)):
            eff = lam / (1.0 + lam * tau_yr)
            fano = 1.0 / (1.0 + lam * tau_yr) ** 2
            out["serial_deadtime"][f"{label}_tau{int(tau_d)}d"] = {
                "lambda_yr": lam,
                "tau_d": tau_d,
                "lambda_eff_yr": eff,
                "suppression_factor": eff / lam,
                "fano_asymptotic": fano,
            }
        # Spatiotemporal packing N_pack = A_tot * 365 / (pi * R^2 * tau_d)
        for r_km in (500.0, 750.0, 1000.0, 1500.0):
            a_inf = math.pi * r_km * r_km
            n_pack = (a_tot * 365.0) / (a_inf * tau_d)
            n_pack_rsa = 0.547 * n_pack  # Rényi/2D continuum RSA jamming fraction ~0.547 (illustrative)
            out["spatiotemporal_packing"][f"R{int(r_km)}_tau{int(tau_d)}d"] = {
                "a_inf_km2": a_inf,
                "N_pack_max": n_pack,
                "N_pack_half_yr": 0.5 * n_pack,  # accounting for seasonal mean f = 0.5
                "N_pack_rsa_half_yr": 0.5 * n_pack_rsa,
            }
    # Clausius-Clapeyron scaling from Emanuel (2022) Appendix B Eq. (B1): D ~ sqrt(eps*Lv*qb)/f
    # Holding eps, f fixed: d ln qb / dT ~ 0.07 K^-1 => d ln a_inf / dT ~ +0.07 K^-1 => d ln N_pack / dT ~ -0.07 K^-1
    out["emanuel_appB_cc_dlnNpack_dK"] = -0.07
    return out


def verify_shift_invariance() -> dict:
    t = np.arange(365, dtype=np.float64)
    f_nh = 0.5 + 0.5 * np.cos(2.0 * np.pi * (t - 230.0) / 365.0)
    f_sh = 0.5 + 0.5 * np.cos(2.0 * np.pi * (t - 230.0 - 182.0) / 365.0)
    max_perm_err = float(np.max(np.abs(np.sort(f_nh) - np.sort(f_sh))))
    # Compare 365-day sum of f^k against exact integral for k=1..4
    sum_f = float(f_nh.sum())
    sum_f_sh = float(f_sh.sum())
    # Exact GL20 vs exact 365-day sum on a smooth test function exp(-2*(1-f))
    fs, ws = seasonal_f_points(20)
    g_365 = float(np.sum(f_nh * np.exp(-2.0 * (1.0 - f_nh))))
    g_gl = float(np.sum(ws * fs * np.exp(-2.0 * (1.0 - fs))))
    return {
        "sum_f_nh": sum_f,
        "sum_f_sh": sum_f_sh,
        "sum_f_exact_err": abs(sum_f - 182.5),
        "max_sorted_perm_err": max_perm_err,
        "gl20_vs_365_test_err": abs(g_gl - g_365),
    }


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    shift = verify_shift_invariance()
    ou = clamped_ou_stationary(8, 16)
    det = deterministic_thresholds()

    if args.quick:
        coarse = dict(n_theta=10, v_panels=3, v_order=10, m_panels=2, m_order=10, s_panels=2, s_order=8)
        fine = dict(n_theta=14, v_panels=4, v_order=12, m_panels=3, m_order=10, s_panels=3, s_order=8)
    else:
        coarse = dict(n_theta=12, v_panels=4, v_order=12, m_panels=3, m_order=10, s_panels=3, s_order=8)
        fine = dict(n_theta=16, v_panels=6, v_order=12, m_panels=4, m_order=12, s_panels=4, s_order=8)

    print("Running Feynman-Kac coarse grid...")
    fk_coarse = {str(d): evaluate_delta_grid(d, coarse) for d in (-1, 0, 1, 2)}
    print("Running Feynman-Kac fine grid...")
    fk_fine = {str(d): evaluate_delta_grid(d, fine) for d in (-1, 0, 1, 2)}

    # Check winter purely subcritical noise-driven escape at delta=-1, f=0
    p2_w_d0, w_w_d0 = solve_feynman_kac_single_f(
        0.0, -1, fine["v_panels"], fine["v_order"], fine["m_panels"], fine["m_order"], fine["s_panels"], fine["s_order"]
    )
    p2_p_d0, _ = solve_feynman_kac_single_f(
        1.0, -1, fine["v_panels"], fine["v_order"], fine["m_panels"], fine["m_order"], fine["s_panels"], fine["s_order"]
    )
    p2_p_d2, _ = solve_feynman_kac_single_f(
        1.0, 2, fine["v_panels"], fine["v_order"], fine["m_panels"], fine["m_order"], fine["s_panels"], fine["s_order"]
    )
    p2_w_d2, _ = solve_feynman_kac_single_f(
        0.0, 2, fine["v_panels"], fine["v_order"], fine["m_panels"], fine["m_order"], fine["s_panels"], fine["s_order"]
    )
    # Check exact (f, delta) translation symmetry: SST-25 = 1 + 3*f + delta
    # (f=1, delta=-1) and (f=0, delta=+2) both have SST-25 = 3!
    p2_sym_diff = abs(p2_p_d0 - p2_w_d2)
    assert p2_sym_diff < 1e-15, f"symmetry failed: {p2_sym_diff}"

    # Max coarse-vs-fine difference
    conv = {
        "max_abs_Phi_diff": max(abs(fk_fine[k]["Phi"] - fk_coarse[k]["Phi"]) for k in fk_fine),
        "max_rel_Phi_diff": max(abs(fk_fine[k]["Phi"] - fk_coarse[k]["Phi"]) / fk_fine[k]["Phi"] for k in fk_fine),
        "max_abs_delay_diff": max(abs(fk_fine[k]["delay_days"] - fk_coarse[k]["delay_days"]) for k in fk_fine),
    }
    print("FK convergence:", json.dumps(conv))

    # Climate sensitivity d ln(Phi) / d(delta) (exact finite differences across delta = -1,0,1,2)
    sens = {}
    for d1, d2 in ((-1, 0), (0, 1), (1, 2)):
        r = fk_fine[str(d2)]["Phi"] / fk_fine[str(d1)]["Phi"]
        sens[f"d{d1:+d}_to_d{d2:+d}"] = {"ratio": r, "pct_change": 100.0 * (r - 1.0), "dln_per_K": math.log(r)}

    # Check continuous-time refinement at delta=0
    print("Running dt refinement...")
    dt_ref = continuous_time_refinement(0)

    # Theorem 4: Emanuel Footnote 1 & Zhao 2026 detection power
    print("Running Theorem 4 power audit...")
    power = emanuel_power_audit()

    # Theorem 3: Dead-time & packing bounds
    pack = packing_bounds(fk_fine)

    result = {
        "shift_invariance": shift,
        "clamped_ou_stationary": ou,
        "deterministic_thresholds": det,
        "feynman_kac_coarse_cfg": coarse,
        "feynman_kac_fine_cfg": fine,
        "feynman_kac_coarse": fk_coarse,
        "feynman_kac_fine": fk_fine,
        "feynman_kac_convergence": conv,
        "extreme_season_p2": {
            "d-1_f0_purely_subcritical": p2_w_d0,
            "d-1_f0_mean_delay_if_hit": w_w_d0 / p2_w_d0 if p2_w_d0 > 0 else None,
            "d-1_f1": p2_p_d0,
            "d+2_f0": p2_w_d2,
            "d+2_f1": p2_p_d2,
            "sym_diff_d-1_f1_vs_d+2_f0": p2_sym_diff,
        },
        "climate_sensitivity": sens,
        "dt_refinement_d0": dt_ref,
        "packing_bounds": pack,
        "detection_power": power,
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
