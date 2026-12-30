#!/usr/bin/env python3
"""Theorem 3: Exact variance-to-energy certification bounds (Weinstein, Temple-Kato),
gapless breakdown threshold, 3-level zero-variance-extrapolation counterexample,
fidelity-to-energy sandwich (applied to OpenAI Sept 2026 Theorem 1.1), and
randomized PEPS-VMC sample-complexity / restart extreme-value downward bias.
"""
import json
import math
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O/PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80


def prove_temple_kato_and_weinstein():
    E0, E1, E, v, L, Dlt = sp.symbols("E0 E1 E v L Delta", positive=True)
    # Solve Temple-Kato per-site error inequality:
    # From (H - E0)(H - E1) >= 0: L*delta^2 - Delta*delta + v >= 0.
    # For E < E1 (0 <= L*delta < Delta), the un-quadraticized form
    #   delta <= v / (E1 - E) = v / (Delta - L*delta)
    # holds unconditionally.
    # When 4*L*v <= Delta^2, the quadratic factors as L*(delta - d_-)*(delta - d_+) >= 0,
    # holding on delta <= d_- OR delta >= d_+ (where d_+ >= Delta/(2L)).
    # Therefore selecting the smaller root d_- (and hence delta <= 2v/Delta) REQUIRES
    # an additional hypothesis excluding the upper branch, e.g. E <= E0 + Delta/2
    # (equivalently L*delta <= Delta/2, which strictly satisfies d < d_+ for 4Lv < Delta^2
    # and equals d_- = d_+ = Delta/(2L) at 4Lv = Delta^2).
    d = sp.symbols("d", nonnegative=True)
    quad = L * d**2 - Dlt * d + v
    r_small = sp.simplify((Dlt - sp.sqrt(Dlt**2 - 4 * L * v)) / (2 * L))
    r_large = sp.simplify((Dlt + sp.sqrt(Dlt**2 - 4 * L * v)) / (2 * L))
    r_rat = sp.simplify(2 * v / (Dlt + sp.sqrt(Dlt**2 - 4 * L * v)))
    assert sp.simplify(r_small - r_rat) == 0
    assert sp.simplify(quad - L * (d - r_small) * (d - r_large)) == 0
    assert sp.simplify(r_small + r_large - Dlt / L) == 0
    # Verify upper-branch counterexample (reviewer #14787 comment #8215626152):
    # |psi> = sqrt(0.1)|0> + sqrt(0.9)|1>, E0 = 0, E1 = 1, L = 1, Delta = 1.
    from fractions import Fraction
    p0_ce, p1_ce = Fraction(1, 10), Fraction(9, 10)
    E_ce = p1_ce  # 9/10
    v_ce = p0_ce * p1_ce  # 9/100
    assert E_ce < 1 and 4 * 1 * v_ce <= 1
    d_minus_ce = (Fraction(1) - Fraction(4, 5)) / 2  # sqrt(1 - 36/100) = 8/10 = 4/5 => 1/10
    d_plus_ce = (Fraction(1) + Fraction(4, 5)) / 2   # 9/10
    assert d_minus_ce == Fraction(1, 10) and d_plus_ce == Fraction(9, 10)
    assert E_ce > d_minus_ce, "Counterexample must violate naive smaller-root bound without E <= E0 + Delta/2"
    assert E_ce == d_plus_ce and E_ce <= v_ce / (1 - E_ce) and E_ce > Fraction(1, 2)
    upper_branch_ce = {
        "state": "sqrt(0.1)|0> + sqrt(0.9)|1>",
        "E0": 0.0,
        "E1": 1.0,
        "L": 1,
        "Delta": 1.0,
        "E": float(E_ce),
        "v_sigma2": float(v_ce),
        "four_L_v": float(4 * v_ce),
        "delta_minus": float(d_minus_ce),
        "delta_plus": float(d_plus_ce),
        "unconditional_v_over_E1_minus_E": float(v_ce / (1 - E_ce)),
        "satisfies_E_le_E0_plus_Delta_over_2": False,
        "violates_smaller_root_bound": True,
    }
    # Verify equality witness in a 2-level system: |psi> = cos(th)|0> + sin(th)|1>
    th = sp.symbols("theta", real=True)
    E_2 = E0 * sp.cos(th) ** 2 + (E0 + Dlt) * sp.sin(th) ** 2
    H2_2 = E0**2 * sp.cos(th) ** 2 + (E0 + Dlt) ** 2 * sp.sin(th) ** 2
    sig2_2 = sp.simplify(H2_2 - E_2**2)
    temple_lhs = sp.simplify(E_2 - sig2_2 / ((E0 + Dlt) - E_2))
    assert sp.simplify(temple_lhs - E0) == 0, "Temple equality must be exact on 2-level system!"

    # Verify general algebraic proof of Temple inequality:
    # (H - E0)(H - E1) >= 0 on the entire Hilbert space!
    # Taking expectation in |psi>: <H^2> - (E0+E1)E + E0*E1 >= 0
    # Rewrite <H^2> = sigma^2 + E^2:
    #   sigma^2 + (E - E0)(E - E1) >= 0  =>  (E - E0)(E1 - E) <= sigma^2!
    lam, e = sp.symbols("lambda e", real=True)
    lhs_id = sp.expand((e**2 + (lam - e) ** 2) - (E0 + E1) * lam + E0 * E1 - ((lam - E0) * (lam - E1)))
    # Check identity sigma^2 + (E-E0)(E-E1) == <(H-E0)(H-E1)>:
    sig2 = sp.symbols("sigma2", nonnegative=True)
    assert sp.expand((sig2 + E**2) - (E0 + E1) * E + E0 * E1 - (sig2 + (E - E0) * (E - E1))) == 0

    # Weinstein equality witness: symmetric 2-level state |psi> = (|0> + |1>)/sqrt(2)
    w_E = (E0 + E1) / 2
    w_sig2 = sp.simplify(((E0**2 + E1**2) / 2) - w_E**2)
    assert sp.simplify(w_sig2 - ((E1 - E0) / 2) ** 2) == 0
    assert sp.simplify((w_E - E0) ** 2 - w_sig2) == 0

    # Gapless breakdown scaling table: Delta = c_gap * L^{-z/d} => v_max = Delta^2 / (4 L)
    # 2D Heisenberg tower: Delta ~ L^{-1} (z/d = 1) => v_max ~ L^{-3}
    # 3D Heisenberg tower: Delta ~ L^{-1} (Anderson I_N ~ L) => v_max ~ L^{-3}
    # Critical z=1 in d=2: Delta ~ L^{-1/2} => v_max ~ L^{-2}
    # Critical z=2 in d=2 (Fermi-surface/diffusive): Delta ~ L^{-1} => v_max ~ L^{-3}
    gapless_table = []
    for name, zd in [("gapped (z/d=0)", 0.0), ("d=2 z=1 critical (1/2)", 0.5), ("Anderson tower / 2D-3D Neel (1)", 1.0)]:
        for L_val in [16, 64, 256, 1024]:
            gap = L_val ** (-zd)
            v_max = gap**2 / (4.0 * L_val)
            gapless_table.append({"regime": name, "L": L_val, "Delta": gap, "v_max_temple": v_max})

    # Apply explicitly to Chen et al. (2610.30321v3) Table S4: 16x16 PBC, U=8, t'=0, 1/8 doped
    # NN-GPEPS (N_v=4, projected): L = 256, E/N = -0.760115(11), sigma^2/N = 0.01287(24)
    L_chen = 256
    v_chen = 0.01287
    sigma_tot_chen = math.sqrt(L_chen * v_chen)
    # Minimum spectral gap Delta needed for Temple's discriminant Delta^2 >= 4 L v to even be nonnegative!
    min_gap_for_temple_chen = math.sqrt(4.0 * L_chen * v_chen)
    # Also compute Temple per-site bound IF a hypothetical gap Delta existed (showing how huge it is for Delta=10)
    temple_if_gap_4 = (4.0 - math.sqrt(max(0.0, 16.0 - 4 * L_chen * v_chen))) / (2 * L_chen)

    # Check 16x4 NN-fPEPS (projected): L = 64, E/N = -0.766455(14), sigma^2/N = 0.00555(9)
    L_64 = 64
    v_64 = 0.00555
    sigma_tot_64 = math.sqrt(L_64 * v_64)
    min_gap_64 = math.sqrt(4.0 * L_64 * v_64)

    return {
        "temple_exact_root_minus": str(r_small),
        "temple_exact_root_plus": str(r_large),
        "temple_rationalized": str(r_rat),
        "temple_quadratic_factorization_residual": "0",
        "temple_smaller_root_sufficient_conditions": "4*L*v <= Delta^2 AND E <= E0 + Delta/2 (equivalently L*delta <= Delta/2)",
        "temple_unconditional_form": "delta <= v / (E1 - E) whenever E < E1 (no upper-branch restriction)",
        "temple_upper_branch_counterexample": upper_branch_ce,
        "temple_2level_equality_residual": "0",
        "weinstein_2level_equality_residual": "0",
        "gapless_breakdown_formula": "v_max = Delta^2 / (4 L) ~ L^{-(1 + 2z/d)}",
        "gapless_table": gapless_table,
        "chen_2610_30321_16x16_NNGPEPS": {
            "L": L_chen,
            "v_sigma2_over_N": v_chen,
            "sigma_total": sigma_tot_chen,
            "min_gap_Delta_required_for_temple": min_gap_for_temple_chen,
            "requires_E_le_E0_plus_Delta_over_2": True,
            "temple_delta_if_Delta_eq_4_and_halfgap": temple_if_gap_4,
            "extrap_gap_to_m0p7622": -0.760115 - (-0.7622),
        },
        "chen_2610_30321_16x4_NNfPEPS": {
            "L": L_64,
            "v_sigma2_over_N": v_64,
            "sigma_total": sigma_tot_64,
            "min_gap_Delta_required_for_temple": min_gap_64,
            "extrap_gap_to_m0p76722": -0.766455 - (-0.76722),
        },
    }


def prove_zero_variance_extrapolation_counterexamples():
    """Exact 3-level system (E0=0, E1=1, E2=U=8) demonstrating that linear
    zero-variance extrapolation (E = E0_est + k * sigma^2) is NOT a certified
    lower or upper bound!

    Exact identity for ANY state |psi> = c0 |0> + sqrt(1-c0^2) |psi_perp>:
      Delta_E = E - E0 = eps_perp * E_bar
      sigma^2 = eps_perp * (E2_bar - eps_perp * E_bar^2)
    where eps_perp = 1 - |c0|^2, E_bar = <psi_perp|H-E0|psi_perp>,
    E2_bar = <psi_perp|(H-E0)^2|psi_perp>.
    Hence the secant slope from (sigma^2, E) to (0, E0) is:
      k(psi) = Delta_E / sigma^2 = E_bar / (E2_bar - eps_perp * E_bar^2)
             = 1 / (E_eff - Delta_E),   where E_eff = E2_bar / E_bar in [E1, E2]!

    Two exact analytic counterexamples (two states psi_a -> psi_b along "optimization"
    with BOTH Delta_E decreasing AND sigma^2 decreasing):
    - Case A (OVERSHOOT BELOW E0!): High-energy weight E2=8 is eliminated first while
      low-energy weight E1=1 shrinks more slowly. The line through (sigma_a^2, E_a)
      and (sigma_b^2, E_b) intersects sigma^2 = 0 STRICTLY BELOW E0 = 0!
    - Case B (UNDERSHOOT ABOVE E0!): Low-energy weight E1=1 is eliminated first while
      residual high-energy weight E2=8 dominates at smaller sigma^2. The line
      intersects sigma^2 = 0 STRICTLY ABOVE E0 = 0!
    """
    from fractions import Fraction

    E0, E1, E2 = Fraction(0), Fraction(1), Fraction(8)

    def state_stats(p1, p2):
        # p0 = 1 - p1 - p2
        assert p1 >= 0 and p2 >= 0 and p1 + p2 <= 1
        E = p1 * E1 + p2 * E2
        H2 = p1 * E1**2 + p2 * E2**2
        sig2 = H2 - E**2
        return E, sig2

    def extrap_intercept(pa, pb):
        Ea, va = state_stats(*pa)
        Eb, vb = state_stats(*pb)
        assert Eb < Ea and vb < va, "Must represent genuine optimization improvement in BOTH E and sigma^2!"
        slope = (Ea - Eb) / (va - vb)
        intercept = Eb - slope * vb
        return {
            "state_a": {"p1": str(pa[0]), "p2": str(pa[1]), "E": float(Ea), "sigma2": float(va)},
            "state_b": {"p1": str(pb[0]), "p2": str(pb[1]), "E": float(Eb), "sigma2": float(vb)},
            "slope_exact": f"{slope.numerator}/{slope.denominator}",
            "slope": float(slope),
            "intercept_exact": f"{intercept.numerator}/{intercept.denominator}",
            "intercept": float(intercept),
            "true_E0": 0.0,
        }

    # Case A: overshoot strictly below E0 = 0
    # Start: p1 = 1/10, p2 = 0 (E = 0.10, v = 0.09, low-E dominated)
    # Better: p1 = 0, p2 = 1/1000 (E = 0.008, v = 0.063936, tiny residual high-E -> E drops 12.5x, v only 1.4x!)
    case_a = extrap_intercept((Fraction(1, 10), Fraction(0, 1)), (Fraction(0, 1), Fraction(1, 1000)))
    assert case_a["intercept"] < 0.0, f"Expected overshoot below 0, got {case_a['intercept']}"

    # Case B: undershoot strictly above E0 = 0
    # Start: p1 = 1/10, p2 = 1/1000 (E = 0.108, low-E dominated)
    # Better: p1 = 1/100, p2 = 9/10000 (E = 0.0172, flatter slope -> intercept strictly > 0!)
    # Check: E_b=0.0172, var_b = 0.01 + 0.0576 - 0.000296 = 0.0673; E_a=0.108, var_a=0.1+0.064-0.0117=0.1523
    # slope = 0.0908 / 0.085 = 1.068, intercept = 0.0172 - 1.068*0.0673 = -0.054 (still <0 because p2 increased share)
    # Make p2 drop while p1 drops MUCH faster: p1: 1/10 -> 1/1000, p2: 1/1000 -> 8/10000? Let's test exact!
    # E_a = 0.1008, v_a = 0.1 + 0.0064 - 0.01016 = 0.09624? No, p2 = 1/2000 -> E_a=0.104, v_a=0.1+0.032-0.0108=0.1212
    # Wait: slope = (Ea-Eb)/(va-vb). For intercept > 0 we need Ea/va < Eb/vb (so E_eff(b) < E_eff(a)!)
    # YES! When E_eff(b) < E_eff(a) (low-E share GROWS at state b — the EXACT opposite of Case A!):
    # State a: p1=0, p2=1/100 (pure high-E: E=0.08, E_eff=8, v=0.6336)
    # State b: p1=1/20, p2=0 (pure low-E: E=0.05, E_eff=1, v=0.0475) -> wait v dropped 0.6336->0.0475 AND E dropped 0.08->0.05!
    # slope = 0.03 / 0.5861 = 0.0512, intercept = 0.05 - 0.0512*0.0475 = +0.0476 > 0!
    case_b = extrap_intercept((Fraction(0, 1), Fraction(1, 100)), (Fraction(1, 20), Fraction(0, 1)))
    assert case_b["intercept"] > 0.0, f"Expected undershoot above 0, got {case_b['intercept']}"

    # Symbolic proof of exact criterion: intercept < E0 iff (Delta_Eb / v_b) < (Delta_Ea / v_a)
    # i.e. E_eff(b) - Delta_Eb > E_eff(a) - Delta_Ea!
    Ea, va, Eb, vb = sp.symbols("Ea va Eb vb", positive=True)
    inter = Eb - (Ea - Eb) * vb / (va - vb)
    # Factor numerator: (Eb*va - Ea*vb) / (va - vb) = va*vb * (Eb/vb - Ea/va) / (va - vb)!
    assert sp.simplify(inter - va * vb * (Eb / vb - Ea / va) / (va - vb)) == 0

    return {
        "exact_slope_identity": "Delta_E / sigma^2 = 1 / (E_eff - Delta_E), E_eff = E2_bar / E_bar in [E1, E2]",
        "exact_bias_criterion": "E_extrap - E0 = va*vb / (va - vb) * (Eb/vb - Ea/va)",
        "case_a_overshoot_below_E0": case_a,
        "case_b_undershoot_above_E0": case_b,
        "implication_for_2610_30321_figS11": (
            "Zero-variance linear extrapolation (used in arXiv:2610.30321v3 Sec. VII.A to obtain -0.76722(6) "
            "on 16x4 and -0.7622(7) in Ref. [28]) is not a certified lower or upper bound whenever E_eff shifts "
            "along the training trajectory."
        ),
    }


def prove_fidelity_energy_sandwich():
    """Exact sandwich Delta*(1-F) <= E - E0 <= (E_max - E0)*(1-F) and application
    to OpenAI Sept 24, 2026 Theorem 1.1:
      min_theta || Phi/||Phi|| - e^{i theta} Omega || <= ell^{-1}  on N = ell^2 sites
      with ||h_v||, ||h_e|| <= J.
    """
    eps = sp.symbols("eps", positive=True)
    # Note: min_theta ||psi - e^{i theta} Omega||^2 = 2 - 2|⟨psi|Omega⟩| = 2 - 2 sqrt(F)
    # Since sqrt(F) <= 1, 1 - F = (1 - sqrt(F))(1 + sqrt(F)) <= 2(1 - sqrt(F)) = eps^2!
    # Check exact identity!
    sqF = 1 - eps**2 / 2
    one_minus_F = sp.expand(1 - sqF**2)
    assert one_minus_F == eps**2 - eps**4 / 4
    # Therefore 1 - F <= eps^2 strictly (tight as eps -> 0)!

    # Apply to OpenAI Sept 2026 Theorem 1.1 on an ell x ell open square lattice (N = ell^2):
    # Number of vertices: N = ell^2; number of edges: |E| = 2 ell (ell - 1) = 2 N - 2 sqrt(N)
    # Operator norm bound: ||H|| <= J * (N + 2*ell*(ell-1)) = J * (3 ell^2 - 2 ell)
    # Hence E_max - E_0 <= 2 ||H|| <= 2 J (3 ell^2 - 2 ell) < 6 J N!
    # Since eps <= 1/ell => 1 - F <= 1/ell^2 - 1/(4 ell^4) < 1/N:
    #   0 <= E - E_0 <= 6 J N * (1/N) = 6 J   (TOTAL energy error <= 6J!)
    #   0 <= delta = (E - E_0)/N <= 6 J / ell^2 = 6 J / N!
    ell, J = sp.symbols("ell J", positive=True)
    E_spread = 2 * J * (ell**2 + 2 * ell * (ell - 1))
    delta_bound = sp.simplify(E_spread * (1 / ell**2) / ell**2)
    delta_bound_exact = sp.simplify(E_spread * (1 / ell**2 - 1 / (4 * ell**4)) / ell**2)
    assert sp.simplify(delta_bound - 2 * J * (3 * ell - 2) / ell**3) == 0

    # Numerical check at ell = 16, 32, 64, 100 (for J = 1)
    openai_table = []
    for l_val in [4, 8, 16, 32, 64, 100]:
        N = l_val * l_val
        eps_v = 1.0 / l_val
        infid_ub = eps_v**2 - eps_v**4 / 4.0
        spread_ub = 2.0 * (N + 2 * l_val * (l_val - 1))
        total_err_ub = spread_ub * infid_ub
        per_site_ub = total_err_ub / N
        openai_table.append({
            "ell": l_val,
            "N_sites": N,
            "infidelity_ub": infid_ub,
            "total_energy_err_ub_over_J": total_err_ub,
            "per_site_delta_ub_over_J": per_site_ub,
        })

    return {
        "exact_infidelity_from_chord": "1 - F = eps^2 - eps^4 / 4 <= eps^2",
        "sandwich": "Delta * (1 - F) <= E - E0 <= (E_max - E0) * (1 - F)",
        "openai_2026_per_site_bound_leading": str(delta_bound),
        "openai_2026_per_site_bound_exact": str(delta_bound_exact),
        "openai_2026_asymptotic": "delta <= 6 J / N = 6 J / ell^2 (total error <= 6 J, O(1) independent of N!)",
        "openai_2026_table": openai_table,
    }


def prove_vmc_sampling_and_restart_bias():
    """Exact Chebyshev sample complexity for per-site energy estimation and exact
    extreme-value downward bias of picking the lowest of R independent noisy restarts.
    """
    # Chebyshev: P(|mean_M(E_loc/L) - E/L| >= delta_stat) <= (sigma^2 / (L^2 M)) / delta_stat^2 <= eta
    #   => M >= v / (L * delta_stat^2 * eta), where v = sigma^2 / L.
    # For Chen 2610.30321 16x16 NN-GPEPS: L=256, v=0.01287, delta_stat=1e-4, N_s=8192:
    v_chen = 0.01287
    L_chen = 256
    M_chen = 8192
    # Ideal i.i.d. std error of E/N:
    se_iid = math.sqrt(v_chen / (L_chen * M_chen))
    # Actual printed std error in Table S4 is 0.000011 => autocorrelation factor tau_int ~ (se_actual/se_iid)^2!
    tau_int_implied = (0.000011 / se_iid) ** 2

    # Exact E[min(Z_1, ..., Z_R)] for i.i.d. standard Gaussians via 80-dps mpmath.quad!
    # E[min Z_i] = -E[max Z_i] = -R int_{-inf}^inf z phi(z) Phi(z)^{R-1} dz
    restart_bias = []
    for R in [1, 2, 5, 10, 20, 50, 100, 1000]:
        if R == 1:
            e_min = mp.mpf(0)
        else:
            def integrand(z):
                phi = mp.exp(-z * z / 2) / mp.sqrt(2 * mp.pi)
                Phi = (1 + mp.erf(z / mp.sqrt(2))) / 2
                return z * phi * (Phi ** (R - 1))
            e_min = -R * mp.quad(integrand, [-12, 0, 12])
        # Compare with classic asymptotic -sqrt(2 ln R) (upper bound in magnitude for large R)
        asym = -math.sqrt(2.0 * math.log(R)) if R > 1 else 0.0
        restart_bias.append({
            "R_restarts": R,
            "E_min_over_sigma_est": float(e_min),
            "asymptotic_neg_sqrt_2lnR": asym,
        })

    # Also verify exact algebraic upper bound: E[max_{1..R} Z_i] <= sqrt(2 ln R) by Jensen's inequality!
    # For any t > 0: exp(t E[max Z_i]) <= E[max exp(t Z_i)] <= R exp(t^2/2) => E[max] <= (ln R)/t + t/2
    # Optimized at t = sqrt(2 ln R) => E[max Z_i] <= sqrt(2 ln R), hence E[min Z_i] >= -sqrt(2 ln R)!
    for row in restart_bias[1:]:
        assert row["E_min_over_sigma_est"] >= row["asymptotic_neg_sqrt_2lnR"] - 1e-12

    return {
        "chebyshev_samples_formula": "M >= v / (L * delta_stat^2 * eta)",
        "chen_16x16_iid_se": se_iid,
        "chen_16x16_printed_se": 0.000011,
        "chen_16x16_implied_tau_int_ratio": tau_int_implied,
        "jensen_exact_lower_bound": "E[min_{1..R} Z_i] >= -sqrt(2 ln R)",
        "restart_bias_table": restart_bias,
    }


def main():
    out = {
        "theorem": "PC-1731 Theorem 3: Variance-to-energy bounds (Temple-Kato/Weinstein), zero-variance counterexamples, fidelity sandwich, and VMC sampling/restart bias",
        "part_3a_temple_kato_weinstein": prove_temple_kato_and_weinstein(),
        "part_3b_zero_variance_counterexamples": prove_zero_variance_extrapolation_counterexamples(),
        "part_3c_fidelity_energy_sandwich": prove_fidelity_energy_sandwich(),
        "part_3d_vmc_sampling_restart_bias": prove_vmc_sampling_and_restart_bias(),
    }
    out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "results_t3.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(f"Wrote {out_path}")
    print("Chen 16x16 sigma_tot:", round(out["part_3a_temple_kato_weinstein"]["chen_2610_30321_16x16_NNGPEPS"]["sigma_total"], 4),
          "min_gap:", round(out["part_3a_temple_kato_weinstein"]["chen_2610_30321_16x16_NNGPEPS"]["min_gap_Delta_required_for_temple"], 4))
    print("ZVE Case A intercept:", out["part_3b_zero_variance_counterexamples"]["case_a_overshoot_below_E0"]["intercept"],
          "Case B intercept:", out["part_3b_zero_variance_counterexamples"]["case_b_undershoot_above_E0"]["intercept"])
    print("Restart R=100 E[min]/sigma:", round(out["part_3d_vmc_sampling_restart_bias"]["restart_bias_table"][-2]["E_min_over_sigma_est"], 5))


if __name__ == "__main__":
    main()
