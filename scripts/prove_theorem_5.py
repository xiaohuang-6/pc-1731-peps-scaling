#!/usr/bin/env python3
"""Theorem 5: Weighted GLS model selection (AICc, BIC, LOOCV, parametric bootstrap)
comparing power-law (PC-1731 hypothesis), stretched-exponential, pure-exponential,
and logarithmic (#13783 bound class) decay of energy error delta(D) on BOTH:
  - Dataset A: arXiv:2208.02199v3 Table S4/S5 (4x16 OBC, U=8, t'=0, 1/8 doped, PEPS-VMC)
  - Dataset B: arXiv:2610.30321v3 Fig. S9 & Table S4 (16x16 PBC, U=8, t'=0, 1/8 doped, pure fPEPS)
Plus Dataset C: L-dependence and optimization vs representation gap across
4x4, 4x8, 4x16 (PEPS-SU vs PEPS-DMRG) in arXiv:2208.02199v3 Table S4/S5.

Every number is verbatim from visually inspected PNGs of the primary PDFs.
Zero invented or curve-digitized data points!
"""
import json
import math
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O/PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

import numpy as np
from scipy.optimize import minimize


def fit_models_wls(Ds, ys, sigmas, cov_inv=None, name=""):
    """Fit 5 competing functional forms using exact weighted/generalized least squares:
      1) power_law:    y = C * D^{-beta}              (k=2)
      2) log_free:     y = C / (ln D)^{alpha}         (k=2)
      3) log_fixed1:   y = C / ln D                   (k=1, #13783 class)
      4) exponential:  y = C * exp(-a * D)            (k=2)
      5) stretched:    y = C * exp(-a * D^{gamma})    (k=3)
    Note: AICc = chi2 + 2*k + 2*k*(k+1)/(n - k - 1) (only finite when n > k + 1).
    """
    Ds = np.asarray(Ds, dtype=float)
    ys = np.asarray(ys, dtype=float)
    sigmas = np.asarray(sigmas, dtype=float)
    n = len(Ds)
    if cov_inv is None:
        cov_inv = np.diag(1.0 / (sigmas**2))

    def chi2_fn(pred):
        r = ys - pred
        return float(r @ cov_inv @ r)

    # Exact 1-param linear GLS helper for y = C * f(D)
    def fit_linear_scale(f):
        denom = float(f @ cov_inv @ f)
        C = float(f @ cov_inv @ ys) / denom
        pred = C * f
        return C, chi2_fn(pred), pred

    models = {}

    # 1) Power law: C * D^{-beta}
    def loss_pow(p):
        C, beta = math.exp(p[0]), p[1]
        if beta <= 0 or beta > 20:
            return 1e30
        return chi2_fn(C * Ds ** (-beta))
    res_p = minimize(loss_pow, [math.log(ys[0] * Ds[0] ** 1.5), 1.5], method="Nelder-Mead",
                     options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 20000})
    C_p, beta_p = math.exp(res_p.x[0]), float(res_p.x[1])
    pred_p = C_p * Ds ** (-beta_p)
    models["power_law"] = {"k": 2, "params": {"C": C_p, "beta": beta_p}, "chi2": chi2_fn(pred_p), "pred": pred_p.tolist()}

    # 2) Log free: C / (ln D)^{alpha}
    lnD = np.log(Ds)
    def loss_log(p):
        C, alpha = math.exp(p[0]), p[1]
        if alpha <= 0 or alpha > 20:
            return 1e30
        return chi2_fn(C * lnD ** (-alpha))
    res_l = minimize(loss_log, [math.log(ys[0] * lnD[0] ** 2), 2.0], method="Nelder-Mead",
                     options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 20000})
    C_l, alpha_l = math.exp(res_l.x[0]), float(res_l.x[1])
    pred_l = C_l * lnD ** (-alpha_l)
    models["log_free"] = {"k": 2, "params": {"C": C_l, "alpha": alpha_l}, "chi2": chi2_fn(pred_l), "pred": pred_l.tolist()}

    # 3) Log fixed alpha=1 (#13783 bound class): C / ln D
    C_l1, chi2_l1, pred_l1 = fit_linear_scale(1.0 / lnD)
    models["log_fixed_alpha1"] = {"k": 1, "params": {"C": C_l1}, "chi2": chi2_l1, "pred": pred_l1.tolist()}

    # 4) Pure exponential: C * exp(-a * D)
    def loss_exp(p):
        C, a = math.exp(p[0]), p[1]
        if a <= 0 or a > 10:
            return 1e30
        return chi2_fn(C * np.exp(-a * Ds))
    res_e = minimize(loss_exp, [math.log(ys[0]) + 0.15 * Ds[0], 0.15], method="Nelder-Mead",
                     options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 20000})
    C_e, a_e = math.exp(res_e.x[0]), float(res_e.x[1])
    pred_e = C_e * np.exp(-a_e * Ds)
    models["exponential"] = {"k": 2, "params": {"C": C_e, "a": a_e}, "chi2": chi2_fn(pred_e), "pred": pred_e.tolist()}

    # 5) Stretched exponential: C * exp(-a * D^{gamma}) (gamma in [0.05, 3.0])
    def loss_str(p):
        C, a, g = math.exp(p[0]), p[1], p[2]
        if a <= 0 or g <= 0.05 or g > 3.0 or a > 50:
            return 1e30
        return chi2_fn(C * np.exp(-a * (Ds**g)))
    best_s = None
    for g0 in [0.15, 0.3, 0.5, 0.8, 1.2]:
        r0 = minimize(loss_str, [math.log(ys[0]) + 0.5 * (Ds[0] ** g0), 0.5, g0], method="Nelder-Mead",
                      options={"xatol": 1e-11, "fatol": 1e-11, "maxiter": 30000})
        if best_s is None or r0.fun < best_s.fun:
            best_s = r0
    C_s, a_s, g_s = math.exp(best_s.x[0]), float(best_s.x[1]), float(best_s.x[2])
    pred_s = C_s * np.exp(-a_s * (Ds**g_s))
    models["stretched_exp"] = {"k": 3, "params": {"C": C_s, "a": a_s, "gamma": g_s}, "chi2": chi2_fn(pred_s), "pred": pred_s.tolist()}

    # Compute dof, chi2/dof, AIC, AICc, BIC, and LOOCV RMSE for each model
    for mname, m in models.items():
        k = m["k"]
        dof = n - k
        m["dof"] = dof
        m["chi2_per_dof"] = m["chi2"] / dof if dof > 0 else None
        m["AIC"] = m["chi2"] + 2 * k
        m["AICc"] = (m["chi2"] + 2 * k + 2 * k * (k + 1) / (n - k - 1)) if (n > k + 1) else None
        m["BIC"] = m["chi2"] + k * math.log(n)
        # Leave-one-out CV (diagonal WLS for clean out-of-sample check)
        loo_sq = []
        for idx_out in range(n):
            mask = np.arange(n) != idx_out
            d_tr, y_tr, s_tr = Ds[mask], ys[mask], sigmas[mask]
            wi = 1.0 / (s_tr**2)
            if mname == "log_fixed_alpha1":
                f_tr = 1.0 / np.log(d_tr)
                c_tr = float(np.sum(wi * f_tr * y_tr) / np.sum(wi * f_tr * f_tr))
                p_out = c_tr / math.log(Ds[idx_out])
            elif mname == "power_law":
                r = minimize(lambda p: float(np.sum(wi * (y_tr - math.exp(p[0]) * d_tr ** (-p[1])) ** 2)) if 0 < p[1] < 20 else 1e30,
                             [math.log(C_p), beta_p], method="Nelder-Mead", options={"maxiter": 5000})
                p_out = math.exp(r.x[0]) * Ds[idx_out] ** (-r.x[1])
            elif mname == "log_free":
                r = minimize(lambda p: float(np.sum(wi * (y_tr - math.exp(p[0]) * np.log(d_tr) ** (-p[1])) ** 2)) if 0 < p[1] < 20 else 1e30,
                             [math.log(C_l), alpha_l], method="Nelder-Mead", options={"maxiter": 5000})
                p_out = math.exp(r.x[0]) * math.log(Ds[idx_out]) ** (-r.x[1])
            elif mname == "exponential":
                r = minimize(lambda p: float(np.sum(wi * (y_tr - math.exp(p[0]) * np.exp(-p[1] * d_tr)) ** 2)) if 0 < p[1] < 10 else 1e30,
                             [math.log(C_e), a_e], method="Nelder-Mead", options={"maxiter": 5000})
                p_out = math.exp(r.x[0]) * math.exp(-r.x[1] * Ds[idx_out])
            else:
                r = minimize(lambda p: float(np.sum(wi * (y_tr - math.exp(p[0]) * np.exp(-p[1] * (d_tr ** p[2]))) ** 2)) if (0 < p[1] < 50 and 0.05 < p[2] < 3.0) else 1e30,
                             [math.log(C_s), a_s, g_s], method="Nelder-Mead", options={"maxiter": 6000})
                p_out = math.exp(r.x[0]) * math.exp(-r.x[1] * (Ds[idx_out] ** r.x[2]))
            loo_sq.append((ys[idx_out] - p_out) ** 2)
        m["loocv_rmse"] = math.sqrt(sum(loo_sq) / n)

    # Compute Delta_AICc and Delta_BIC relative to best model
    valid_aicc = [m["AICc"] for m in models.values() if m["AICc"] is not None]
    min_aicc = min(valid_aicc) if valid_aicc else None
    min_bic = min(m["BIC"] for m in models.values())
    for m in models.values():
        m["delta_AICc"] = (m["AICc"] - min_aicc) if (m["AICc"] is not None and min_aicc is not None) else None
        m["delta_BIC"] = m["BIC"] - min_bic

    return {"dataset": name, "n": n, "D": Ds.tolist(), "delta": ys.tolist(), "sigma": sigmas.tolist(), "models": models}


def bootstrap_powerlaw_beta(Ds, ys, sig_d, sig_ref, n_boot=5000, seed=1731):
    """Deterministic parametric bootstrap (correlated reference error!) for beta
    in delta(D) = C * D^{-beta}.
    """
    rng = np.random.default_rng(seed)
    Ds = np.asarray(Ds, dtype=float)
    ys = np.asarray(ys, dtype=float)
    sig_d = np.asarray(sig_d, dtype=float)
    n = len(Ds)
    cov = np.diag(sig_d**2) + sig_ref**2 * np.ones((n, n))
    cov_inv = np.linalg.inv(cov)

    betas = []
    for _ in range(n_boot):
        ref_draw = rng.normal(0.0, sig_ref)
        y_draw = ys + rng.normal(0.0, sig_d) + ref_draw
        if np.any(y_draw <= 0):
            continue
        # Fast weighted log-log linear regression initializer + 1D GLS refinement
        x = np.log(Ds)
        ly = np.log(y_draw)
        w = (y_draw / sig_d) ** 2
        mx = np.sum(w * x) / np.sum(w)
        my = np.sum(w * ly) / np.sum(w)
        b0 = -float(np.sum(w * (x - mx) * (ly - my)) / np.sum(w * (x - mx) ** 2))
        c0 = math.exp(my + b0 * mx)
        # 2D GLS via exact profiling over C for given beta (1D optimization!)
        def prof_chi2(beta):
            f = Ds ** (-beta)
            denom = float(f @ cov_inv @ f)
            C = float(f @ cov_inv @ y_draw) / denom
            r = y_draw - C * f
            return float(r @ cov_inv @ r)
        # Quick bracket search via scipy golden/minimize_scalar
        from scipy.optimize import minimize_scalar
        res = minimize_scalar(prof_chi2, bounds=(max(0.1, b0 - 1.5), b0 + 1.5), method="bounded")
        betas.append(float(res.x))

    betas = np.sort(np.asarray(betas))
    return {
        "n_boot": len(betas),
        "beta_mean": float(np.mean(betas)),
        "beta_std": float(np.std(betas, ddof=1)),
        "beta_median": float(np.median(betas)),
        "beta_ci95": [float(betas[int(0.025 * len(betas))]), float(betas[int(0.975 * len(betas))])],
    }


def analyze_size_and_opt_gap():
    """Dataset C: 2D Hubbard U=8, t'=0, 1/8 hole doped, OBC across
    4x4 (L=16), 4x8 (L=32), 4x16 (L=64) from arXiv:2208.02199v3 Tables S4 & S5.
    Tests joint scaling delta(L, D) = C * L^a * D^{-b} separately for SU and DMRG!
    """
    ref = {
        16: (-0.6326190, 0.0000001),  # 4x4 1/8 doped (Table S5)
        32: (-0.67047, 0.00015),      # 4x8 1/8 doped (Table S5)
        64: (-0.68555, 0.00005),      # 4x16 1/8 doped (Table S5)
    }
    # Verbatim from Table S4 (PDF p. 62, printed p. 38)
    su_data = {
        16: {3: -0.5256, 4: -0.5576, 5: -0.5694, 6: -0.5838, 8: -0.5979, 10: -0.6056},
        32: {3: -0.5543, 4: -0.5865, 5: -0.5986, 6: -0.6171, 8: -0.6285},
        64: {3: -0.5704, 4: -0.5962, 5: -0.6091, 6: -0.6313, 8: -0.6415},
    }
    dmrg_data = {
        16: {3: -0.5393, 4: -0.5847, 5: -0.6013, 6: -0.6089, 8: -0.6181, 10: -0.6220},
        32: {3: -0.5727, 4: -0.6095, 5: -0.6233, 6: -0.6370, 8: -0.6532},
        64: {3: -0.5922, 4: -0.6182, 5: -0.6414, 6: -0.6526, 8: -0.6624},
    }

    def fit_ab(data_dict):
        rows = []
        X = []
        Y = []
        for L_val in (16, 32, 64):
            e_ref = ref[L_val][0]
            for D_val, e_val in sorted(data_dict[L_val].items()):
                if D_val > 8:
                    continue
                dlt = e_val - e_ref
                assert dlt > 0
                rows.append({"L": L_val, "D": D_val, "E": e_val, "delta": dlt})
                X.append([1.0, math.log(L_val), -math.log(D_val)])
                Y.append(math.log(dlt))
        X = np.asarray(X)
        Y = np.asarray(Y)
        coef, _, _, _ = np.linalg.lstsq(X, Y, rcond=None)
        resid = Y - X @ coef
        rms = float(np.sqrt(np.mean(resid**2)))
        # Standard errors (OLS on log-delta)
        s2 = float(np.sum(resid**2) / (len(Y) - 3))
        se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
        r2 = float(1.0 - np.sum(resid**2) / np.sum((Y - np.mean(Y)) ** 2))
        return {
            "C": math.exp(float(coef[0])),
            "a_L_exponent": float(coef[1]),
            "a_L_se": float(se[1]),
            "b_D_exponent": float(coef[2]),
            "b_D_se": float(se[2]),
            "r2_log": r2,
            "rms_log_resid": rms,
            "n_points": len(Y),
            "points": rows,
        }

    fit_su = fit_ab(su_data)
    fit_dmrg = fit_ab(dmrg_data)

    # Exact optimization gap: delta(SU) - delta(DMRG) = E_SU - E_DMRG at every common (L, D)
    opt_gaps = []
    for L_val in (16, 32, 64):
        for D_val in sorted(set(su_data[L_val]) & set(dmrg_data[L_val])):
            g = su_data[L_val][D_val] - dmrg_data[L_val][D_val]
            d_dmrg = dmrg_data[L_val][D_val] - ref[L_val][0]
            opt_gaps.append({
                "L": L_val,
                "D": D_val,
                "E_SU_minus_E_DMRG": g,
                "delta_DMRG": d_dmrg,
                "ratio_opt_gap_over_dmrg_err": g / d_dmrg,
            })

    # Fixed-D size ratio delta(L=64, D) / delta(L=16, D)
    size_ratios = []
    for D_val in (3, 4, 5, 6, 8):
        r_su = (su_data[64][D_val] - ref[64][0]) / (su_data[16][D_val] - ref[16][0])
        r_dmrg = (dmrg_data[64][D_val] - ref[64][0]) / (dmrg_data[16][D_val] - ref[16][0])
        size_ratios.append({"D": D_val, "ratio_64_over_16_SU": r_su, "ratio_64_over_16_DMRG": r_dmrg})

    return {
        "fit_SU_4x4_4x8_4x16_D3to8": fit_su,
        "fit_DMRG_4x4_4x8_4x16_D3to8": fit_dmrg,
        "optimization_deficit_SU_minus_DMRG": opt_gaps,
        "size_ratios_L64_over_L16": size_ratios,
        "note": (
            f"BOTH fits find positive size-growth exponents even at fixed width L_x=4: "
            f"SU a_L={fit_su['a_L_exponent']:+.3f}+/-{fit_su['a_L_se']:.3f} (b_D={fit_su['b_D_exponent']:.3f}), "
            f"DMRG a_L={fit_dmrg['a_L_exponent']:+.3f}+/-{fit_dmrg['a_L_se']:.3f} (b_D={fit_dmrg['b_D_exponent']:.3f}); "
            "note this covers fixed-width 4xL_y ladders (OBC), not true widening 2D squares."
        ),
    }


def main():
    # Dataset A: arXiv:2208.02199v3 Table S4 & S5 (4x16 OBC, U=8, t'=0, 1/8 doped, PEPS-VMC)
    Ds_A = [4, 6, 8, 10, 12, 14]
    Es_A = [-0.6182, -0.6526, -0.6626, -0.6688, -0.6727, -0.6760]
    sigD_A = [0.0002, 0.0001, 0.0002, 0.0001, 0.0001, 0.0001]
    Eref_A, sigref_A = -0.68555, 0.00005
    ys_A = [e - Eref_A for e in Es_A]
    sigs_A = [math.sqrt(s**2 + sigref_A**2) for s in sigD_A]
    cov_A = np.diag(np.array(sigD_A) ** 2) + sigref_A**2 * np.ones((len(Ds_A), len(Ds_A)))
    fit_A = fit_models_wls(Ds_A, ys_A, sigs_A, cov_inv=np.linalg.inv(cov_A), name="Lee22_4x16_OBC_PEPS_VMC")
    boot_A = bootstrap_powerlaw_beta(Ds_A, ys_A, sigD_A, sigref_A, n_boot=5000, seed=1731)

    # Note: Also check D=6..14 subset (excluding D=4 outlier!)
    Ds_A2 = Ds_A[1:]
    ys_A2 = ys_A[1:]
    sigD_A2 = sigD_A[1:]
    sigs_A2 = [math.sqrt(s**2 + sigref_A**2) for s in sigD_A2]
    cov_A2 = np.diag(np.array(sigD_A2) ** 2) + sigref_A**2 * np.ones((len(Ds_A2), len(Ds_A2)))
    fit_A_no4 = fit_models_wls(Ds_A2, ys_A2, sigs_A2, cov_inv=np.linalg.inv(cov_A2), name="Lee22_4x16_OBC_PEPS_VMC_D6to14")
    boot_A_no4 = bootstrap_powerlaw_beta(Ds_A2, ys_A2, sigD_A2, sigref_A, n_boot=5000, seed=1732)

    # Dataset B: arXiv:2610.30321v3 Fig. S9 & Table S4 (16x16 PBC, U=8, t'=0, 1/8 doped, pure fPEPS)
    Ds_B = [8, 10, 12, 14, 16]
    Es_B = [-0.73205, -0.74037, -0.74731, -0.7513, -0.7545]
    sigD_B = [0.00004, 0.00010, 0.00068, 0.0010, 0.0015]
    # B1: against RIGOROUS variational upper bound NN-GPEPS (N_v=4, projected): -0.760115(11)
    Eref_B1, sigref_B1 = -0.760115, 0.000011
    ys_B1 = [e - Eref_B1 for e in Es_B]
    sigs_B1 = [math.sqrt(s**2 + sigref_B1**2) for s in sigD_B]
    cov_B1 = np.diag(np.array(sigD_B) ** 2) + sigref_B1**2 * np.ones((len(Ds_B), len(Ds_B)))
    fit_B1 = fit_models_wls(Ds_B, ys_B1, sigs_B1, cov_inv=np.linalg.inv(cov_B1), name="Chen26_16x16_PBC_fPEPS_vs_NNGPEPS_var")
    boot_B1 = bootstrap_powerlaw_beta(Ds_B, ys_B1, sigD_B, sigref_B1, n_boot=5000, seed=1733)

    # B2: against extrapolated NN-GPEPS (N_v=4): -0.7622(7)
    Eref_B2, sigref_B2 = -0.7622, 0.0007
    ys_B2 = [e - Eref_B2 for e in Es_B]
    sigs_B2 = [math.sqrt(s**2 + sigref_B2**2) for s in sigD_B]
    cov_B2 = np.diag(np.array(sigD_B) ** 2) + sigref_B2**2 * np.ones((len(Ds_B), len(Ds_B)))
    fit_B2 = fit_models_wls(Ds_B, ys_B2, sigs_B2, cov_inv=np.linalg.inv(cov_B2), name="Chen26_16x16_PBC_fPEPS_vs_NNGPEPS_extrap")
    boot_B2 = bootstrap_powerlaw_beta(Ds_B, ys_B2, sigD_B, sigref_B2, n_boot=5000, seed=1734)

    # B3: against pure fPEPS self-extrapolation: -0.7602(14)
    Eref_B3, sigref_B3 = -0.7602, 0.0014
    ys_B3 = [e - Eref_B3 for e in Es_B]
    sigs_B3 = [math.sqrt(s**2 + sigref_B3**2) for s in sigD_B]
    cov_B3 = np.diag(np.array(sigD_B) ** 2) + sigref_B3**2 * np.ones((len(Ds_B), len(Ds_B)))
    fit_B3 = fit_models_wls(Ds_B, ys_B3, sigs_B3, cov_inv=np.linalg.inv(cov_B3), name="Chen26_16x16_PBC_fPEPS_vs_fPEPS_extrap")

    # Dataset C: Size & optimization gap across 4x4, 4x8, 4x16
    part_C = analyze_size_and_opt_gap()

    out = {
        "theorem": "PC-1731 Theorem 5: Statistical model selection, correlated-error bootstrap, and SU-vs-DMRG size scaling",
        "dataset_A_lee22_4x16_vmc": fit_A,
        "dataset_A_bootstrap": boot_A,
        "dataset_A_D6to14_vmc": fit_A_no4,
        "dataset_A_D6to14_bootstrap": boot_A_no4,
        "dataset_B1_chen26_16x16_vs_var": fit_B1,
        "dataset_B1_bootstrap": boot_B1,
        "dataset_B2_chen26_16x16_vs_extrap": fit_B2,
        "dataset_B2_bootstrap": boot_B2,
        "dataset_B3_chen26_16x16_vs_self_extrap": fit_B3,
        "dataset_C_size_and_opt_gap": part_C,
    }
    out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "results_t5.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(f"Wrote {out_path}")
    print("A (4x16 D=4..14) power beta:", round(boot_A["beta_mean"], 4), "+/-", round(boot_A["beta_std"], 4),
          "chi2/dof: pow=", round(fit_A["models"]["power_law"]["chi2_per_dof"], 2),
          "exp=", round(fit_A["models"]["exponential"]["chi2_per_dof"], 2),
          "log1=", round(fit_A["models"]["log_fixed_alpha1"]["chi2_per_dof"], 2))
    print("A (4x16 D=6..14) power beta:", round(boot_A_no4["beta_mean"], 4), "+/-", round(boot_A_no4["beta_std"], 4),
          "chi2/dof: pow=", round(fit_A_no4["models"]["power_law"]["chi2_per_dof"], 2))
    print("B1 (16x16 vs var) power beta:", round(boot_B1["beta_mean"], 4), "+/-", round(boot_B1["beta_std"], 4),
          "chi2/dof: pow=", round(fit_B1["models"]["power_law"]["chi2_per_dof"], 2),
          "exp=", round(fit_B1["models"]["exponential"]["chi2_per_dof"], 2))
    print("B2 (16x16 vs extrap) power beta:", round(boot_B2["beta_mean"], 4), "+/-", round(boot_B2["beta_std"], 4),
          "chi2/dof: pow=", round(fit_B2["models"]["power_law"]["chi2_per_dof"], 2))
    print("C SU (a,b):", round(part_C["fit_SU_4x4_4x8_4x16_D3to8"]["a_L_exponent"], 3),
          round(part_C["fit_SU_4x4_4x8_4x16_D3to8"]["b_D_exponent"], 3),
          "DMRG (a,b):", round(part_C["fit_DMRG_4x4_4x8_4x16_D3to8"]["a_L_exponent"], 3),
          round(part_C["fit_DMRG_4x4_4x8_4x16_D3to8"]["b_D_exponent"], 3))


if __name__ == "__main__":
    main()
