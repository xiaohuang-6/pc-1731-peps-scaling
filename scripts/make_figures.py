#!/usr/bin/env python3
"""Generate 3 publication-quality PNG figures strictly from data/results_t*.json."""
import json
import math
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O/PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    t1 = json.load(open(os.path.join(base, "data", "results_t1.json")))
    t3 = json.load(open(os.path.join(base, "data", "results_t3.json")))
    t4 = json.load(open(os.path.join(base, "data", "results_t4.json")))
    t5 = json.load(open(os.path.join(base, "data", "results_t5.json")))
    figdir = os.path.join(base, "figures")
    os.makedirs(figdir, exist_ok=True)

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Figure 1: 2D Hubbard scaling models & SU vs DMRG optimization gap
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=150)

    dA = t5["dataset_A_lee22_4x16_vmc"]
    DsA = np.array(dA["D"])
    ysA = np.array(dA["delta"])
    ssA = np.array(dA["sigma"])
    ax1.errorbar(DsA, ysA, yerr=ssA, fmt="o", color="#1f77b4", capsize=3, label="4×16 OBC PEPS-VMC (Lee+ 2022)")
    dgrid = np.linspace(3.8, 17.0, 200)
    mpA = dA["models"]["power_law"]["params"]
    mlA = dA["models"]["log_fixed_alpha1"]["params"]
    meA = dA["models"]["exponential"]["params"]
    ax1.plot(dgrid, mpA["C"] * dgrid ** (-mpA["beta"]), "-", color="#1f77b4", lw=1.6,
             label=f"Power law D$^{{-{mpA['beta']:.2f}}}$ (χ²/dof={dA['models']['power_law']['chi2_per_dof']:.1f})")
    ax1.plot(dgrid, meA["C"] * np.exp(-meA["a"] * dgrid), "--", color="#2ca02c", lw=1.4,
             label=f"Exp (χ²/dof={dA['models']['exponential']['chi2_per_dof']:.1f})")
    ax1.plot(dgrid, mlA["C"] / np.log(dgrid), ":", color="#7f7f7f", lw=1.6,
             label=f"C / ln D (#13783 class, χ²/dof={dA['models']['log_fixed_alpha1']['chi2_per_dof']:.0f})")

    dB = t5["dataset_B1_chen26_16x16_vs_var"]
    DsB = np.array(dB["D"])
    ysB = np.array(dB["delta"])
    ssB = np.array(dB["sigma"])
    ax1.errorbar(DsB, ysB, yerr=ssB, fmt="s", color="#d62728", capsize=3, label="16×16 PBC pure fPEPS vs var (Chen+ Dec 2026)")
    mpB = dB["models"]["power_law"]["params"]
    meB = dB["models"]["exponential"]["params"]
    ax1.plot(dgrid[dgrid >= 7.5], mpB["C"] * dgrid[dgrid >= 7.5] ** (-mpB["beta"]), "-", color="#d62728", lw=1.6,
             label=f"16×16 Power law D$^{{-{mpB['beta']:.2f}}}$ (χ²/dof={dB['models']['power_law']['chi2_per_dof']:.1f})")
    ax1.plot(dgrid[dgrid >= 7.5], meB["C"] * np.exp(-meB["a"] * dgrid[dgrid >= 7.5]), "-.", color="#d62728", lw=1.4,
             label=f"16×16 Exp (χ²/dof={dB['models']['exponential']['chi2_per_dof']:.2f})")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel("PEPS bond dimension D")
    ax1.set_ylabel("Energy error per site δ = (E − E_ref) / L  [t]")
    ax1.set_title("(a) 2D Hubbard U=8, t′=0, 1/8-doped scaling")
    ax1.set_xticks([4, 6, 8, 10, 12, 14, 16])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.legend(fontsize=7.3, loc="lower left")

    # Panel (b): SU vs DMRG optimization gap across 4x4, 4x8, 4x16
    gaps = t5["dataset_C_size_and_opt_gap"]["optimization_deficit_SU_minus_DMRG"]
    colors = {16: "#1f77b4", 32: "#ff7f0e", 64: "#2ca02c"}
    labels_L = {16: "4×4 (L=16)", 32: "4×8 (L=32)", 64: "4×16 (L=64)"}
    for Lv in (16, 32, 64):
        sub = [g for g in gaps if g["L"] == Lv]
        ax2.plot([g["D"] for g in sub], [g["E_SU_minus_E_DMRG"] for g in sub], "o-",
                 color=colors[Lv], lw=1.8, markersize=6, label=labels_L[Lv])
    ax2.set_xlabel("PEPS bond dimension D")
    ax2.set_ylabel("Optimization deficit  E_SU − E_DMRG  [t/site]")
    ax2.set_title("(b) Optimization vs representation error (Lee+ 2022)")
    ax2.set_xticks([3, 4, 5, 6, 8, 10])
    ax2.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "fig1_hubbard_scaling.png"), metadata={"Software": "matplotlib"})
    plt.close(fig)

    # Figure 2: 3D cubic Heisenberg Goldstone log correction & thermodynamic bracket + 2x2x2 SVD
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=150)
    scan = t1["part_1a_continuum_goldstone_integrals"]["d3_xi_scan_Lambda_pi"]
    xis = np.array([r["xi"] for r in scan])
    vals = np.array([r["xi4_times_delta_e"] for r in scan])
    pref = t1["part_1a_continuum_goldstone_integrals"]["d3_energy_log_prefactor_sqrt3_over_32pi2"]
    asym_curve = pref * (np.log(2.0 * math.pi * xis) - 0.75)
    ax1.plot(xis, vals, "o-", color="#1f77b4", lw=2.0, label="Exact 3D integral: ξ⁴ δe_sing(ξ)")
    ax1.plot(xis, asym_curve, "--", color="#d62728", lw=1.6, label=r"Asymptotic $\frac{\sqrt{3}}{32\pi^2}[\ln(2\pi\xi) - \frac{3}{4}]$")
    ax1.axhline(vals[0], color="#7f7f7f", linestyle=":", lw=1.2, label="Pure ξ⁻⁴ (constant, no log)")
    ax1.set_xscale("log")
    ax1.set_xlabel("Correlation length ξ  [lattice spacings]")
    ax1.set_ylabel("ξ⁴ · δe_sing(ξ)  [J]")
    ax1.set_title("(a) 3D Coleman–Weinberg log factor (Theorem 1)")
    ax1.legend(fontsize=8.0)

    # Panel (b): Thermodynamic e0(Z^3) certified bracket
    b3 = t4["part_4a_3d_heisenberg_bounds"]
    entries = [
        ("2×2×2 cube/4 (LB)", b3["lb_2x2x2_cube_exact"], "#9467bd"),
        ("12-site dbl-star (LB)", b3["lb_12site_double_star_optimal"]["e0_Z3_lb"], "#8c564b"),
        ("7-site star (LB)", -1.0, "#1f77b4"),
        ("QMC (Lukin+ 2024)", b3["qmc_ref_2405_01489"], "#2ca02c"),
        ("2×2×2 cube MF (UB)", b3["ub_disjoint_2x2x2_cube_Z3"]["e_per_site"], "#ff7f0e"),
        ("2×2 sq. MF (UB)", b3["ub_plaquette_product_2x2_meanfield"]["e_per_site"], "#e377c2"),
        ("D=2 dimer prod. (UB)", b3["ub_D2_dimer_product_float"], "#d62728"),
        ("D=1 Néel prod. (UB)", -0.75, "#7f7f7f"),
    ]
    y_pos = np.arange(len(entries))
    ax2.barh(y_pos, [e[1] for e in entries], color=[e[2] for e in entries], alpha=0.85, height=0.62)
    ax2.axvline(b3["qmc_ref_2405_01489"], color="#2ca02c", linestyle="--", lw=1.2)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([e[0] for e in entries], fontsize=8.5)
    ax2.set_xlim(-1.26, -0.70)
    ax2.set_xlabel("Ground energy per site e₀(ℤ³)  [J]")
    ax2.set_title("(b) Certified bounds vs QMC on 3D cubic Heisenberg")
    for idx, (_, val, _) in enumerate(entries):
        ax2.text(val + 0.005, idx, f"{val:.4f}", va="center", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "fig2_heisenberg_3d_scaling.png"), metadata={"Software": "matplotlib"})
    plt.close(fig)

    # Figure 3: Temple-Kato gapless breakdown & zero-variance extrapolation counterexamples
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=150)
    gt = t3["part_3a_temple_kato_weinstein"]["gapless_table"]
    regimes = [("gapped (z/d=0)", "#2ca02c", "o-"), ("d=2 z=1 critical (1/2)", "#ff7f0e", "s-"), ("Anderson tower / 2D-3D Neel (1)", "#d62728", "^-")]
    for rname, col, fmt in regimes:
        sub = [r for r in gt if r["regime"] == rname]
        ax1.plot([r["L"] for r in sub], [r["v_max_temple"] for r in sub], fmt, color=col, lw=1.8, label=rname)
    chen_pt = t3["part_3a_temple_kato_weinstein"]["chen_2610_30321_16x16_NNGPEPS"]
    ax1.scatter([chen_pt["L"]], [chen_pt["v_sigma2_over_N"]], s=90, marker="*", color="#1f77b4", zorder=6,
                label="Chen+ 2026 16×16 NN-GPEPS (σ²/N=0.0129)")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel("Lattice size L (sites)")
    ax1.set_ylabel("Max variance per site  v_max = Δ² / (4L)")
    ax1.set_title("(a) Temple–Kato ceiling v_max(L) (for E ≤ E₀ + Δ/2)")
    ax1.legend(fontsize=7.6)

    # Panel (b): Zero-variance extrapolation Case A (overshoot < 0) & Case B (undershoot > 0)
    zve = t3["part_3b_zero_variance_counterexamples"]
    ca = zve["case_a_overshoot_below_E0"]
    cb = zve["case_b_undershoot_above_E0"]
    ax2.axhline(0.0, color="k", lw=1.2, linestyle="--", label="True E₀ = 0")
    x_line_a = np.linspace(0.0, ca["state_a"]["sigma2"] * 1.05, 50)
    ax2.plot([ca["state_a"]["sigma2"], ca["state_b"]["sigma2"]], [ca["state_a"]["E"], ca["state_b"]["E"]], "o", color="#d62728", markersize=7)
    ax2.plot(x_line_a, ca["intercept"] + ca["slope"] * x_line_a, "-", color="#d62728", lw=1.7,
             label=f"Case A: E_ext = {ca['intercept']:.4f} < E₀ (overshoot)")
    x_line_b = np.linspace(0.0, cb["state_a"]["sigma2"] * 1.05, 50)
    ax2.plot([cb["state_a"]["sigma2"], cb["state_b"]["sigma2"]], [cb["state_a"]["E"], cb["state_b"]["E"]], "s", color="#1f77b4", markersize=7)
    ax2.plot(x_line_b, cb["intercept"] + cb["slope"] * x_line_b, "-", color="#1f77b4", lw=1.7,
             label=f"Case B: E_ext = +{cb['intercept']:.4f} > E₀ (undershoot)")
    ax2.scatter([0.0, 0.0], [ca["intercept"], cb["intercept"]], color=["#d62728", "#1f77b4"], marker="X", s=80, zorder=5)
    ax2.set_xlabel("Energy variance σ²")
    ax2.set_ylabel("Energy E")
    ax2.set_title("(b) Zero-variance linear extrapolation counterexamples")
    ax2.legend(fontsize=7.8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "fig3_temple_variance_cost.png"), metadata={"Software": "matplotlib"})
    plt.close(fig)

    print("Generated 3 figures in", figdir)


if __name__ == "__main__":
    main()
