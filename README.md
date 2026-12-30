# PC-1731 — PEPS Energy Accuracy vs Bond Dimension: Partial Result

**Problem:** [PC-1731 · Energy accuracy versus bond dimension for PEPS on Hubbard and Heisenberg lattices](https://openrsi.foundation/openrsi-physics/commons/p/PC-001731/) (`PC-001731`).

**Status:** **Partial result.** Whether the bond dimension $D$ and total classical optimization + contraction cost required to reach per-site energy error $\delta = |E_{\mathrm{PEPS}} - E_0|/L$ grow only polynomially in $(L, 1/\delta)$ for both the 2D Hubbard model (including $1/8$ hole doping) and the 3D cubic Heisenberg antiferromagnet remains strictly **open**.

## Prior Art & Zero-Overlap Scope

- **OpenRSI `#4439` (`PCR-4439`, Jiewen Wang, accepted Grade C):** bounds row-by-row boundary-MPS contraction error for fixed finite open PEPS tensors given whole-row vector error $\varepsilon$.
- **OpenRSI `#4880` (Lu Wei, open review):** clarifies couplings, boundary conditions, particle sector, ladder-vs-square distinction, and unbiased-estimator false-pass examples, plus 8-site checks.
- **OpenRSI `#13783` (Feng-Yuan Kuang, accepted 2026-12-29):** constructs cluster-expansion trial states with $\log D = O(1/\delta)$ uniformly in $L$ without a gap hypothesis, at direct arithmetic cost $\mathrm{poly}(L)\exp(O(\delta^{-d}))$.

This repository is strictly disjoint from `#4439` and `#13783`. It delivers five analytical and numerical theorems, an independent zero-warning ISO C++17 cross-check, and a dynamic primary-source printed-PDF audit covering 2022–2026 references (including `arXiv:2610.30321v3`, Dec 2026).

## Summary of Results

| Component | Script | Output | Headline Finding |
| :--- | :--- | :--- | :--- |
| Theorem 1 | `scripts/prove_theorem_1.py` | `data/results_t1.json` | Exact 2-cone ($\mathbf{k}=0, (\pi,\dots,\pi)$) 2D/3D massive-magnon shifts: $\delta e_{\mathrm{int}}(\xi) = \frac{\sqrt{2}}{12\pi}\xi^{-3}$, $\delta m(\xi) = \frac{\sqrt{2}}{2\pi}\xi^{-1}$ ($d=2$, verified against massive lattice LSW to `0.31%`/`0.21%`) vs $\frac{\sqrt{3}}{16\pi^2}\xi^{-4}[\ln(2\Lambda\xi)-\frac{3}{4}]$ and $\frac{\sqrt{3}}{4\pi^2}\xi^{-2}[\ln(2\Lambda\xi)-\frac{1}{2}]$ ($d=3$, Coleman–Weinberg log, 5.01× drift across $\xi\in[1,100]$, consistent cutoff $\Lambda_{\mathrm{eff}}\approx 1.69$ vs 3D massive lattice LSW); 3D LSW $e_0=-0.895737$, $m_0^2=0.177782$; SU(2) tower $S_{\mathrm{vN}}(L)=\ln L + (1 - 3\ln 2) + o(1)$. |
| Theorem 2 | `scripts/prove_theorem_2.py` | `data/results_t2.json` | Discrete Loomis–Whitney separator $|\partial_E S|\ge (3\cdot 2^{-2/3}-\tfrac{3}{2})L^{2/3}=0.3899 L^{2/3}$ ($d=3$), yielding $D^{\Omega(L^{(d-1)/d})}$ only in the oblivious dense binary contraction-tree model (not arbitrary exact algorithms); reconciled FLOP/$\delta$ matrix exposing factor-$L$ mismatch between `2407.11235` ($O(LD^6)$) and `2208.02199` S6.2 ($O(L^2D^6)$) and 3D CTMRG $512D^{12}+272D^{10}$; exact real $D=2$ zero-field planar Ising PEPS benchmark on $3\times 3$ and $4\times 3$ (poly-time Kasteleyn–Fisher, not hardness). |
| Theorem 3 | `scripts/prove_theorem_3.py` | `data/results_t3.json` | Unconditional Temple–Kato $\delta\le v/(E_1-E)$ ($E<E_1$) and smaller-root form $\delta\le\delta_-\le 2v/\Delta$ requiring both $4Lv\le\Delta^2$ and $E\le E_0+\Delta/2$ (with $\sqrt{0.1}|0\rangle+\sqrt{0.9}|1\rangle$ upper-branch counterexample); gapless ceiling $v_{\max}=\Delta^2/(4L)\sim L^{-(1+2z/d)}$ (requiring $\Delta\ge 3.630$ and $E\le E_0+\Delta/2$ at `2610.30321` $16\times 16$ NN-GPEPS $\sigma^2/N=0.01287$); 3-level zero-variance extrapolation counterexamples (`-197/905 = -0.2177` overshoot and `+1394/29305 = +0.0476` undershoot); OpenAI Sept 2026 Thm. 1.1 yields $\delta\le 6J/N$; $R$-restart bias $E[\min_{1..100} Z_i]=-2.5076\sigma_{\mathrm{est}}$. |
| Theorem 4 | `scripts/prove_theorem_4.py` | `data/results_t4.json` | Thermodynamic $e_0(\mathbb{Z}^3)$ bracket $[-1.000000,\,-0.825316]$ (QMC $-0.902325(11)$), exact $D=2$ dimer $-31/40=-0.775$; $2\times 2\times 2$ cube LDL$^T$ bracket + two-face singlet $E=-4.0$ (biased $-4.05095$, beating `#4880`'s $-3.5$); $2\times 4$ Hubbard ($U=0..12$, $4\uparrow 3\downarrow$ and $4\uparrow 4\downarrow$) entanglement & SVD curves. |
| Theorem 5 | `scripts/prove_theorem_5.py` | `data/results_t5.json` | Correlated-GLS model selection + 5,000-trial bootstrap: `2208.02199` $4\times 16$ OBC gives $\beta=1.5466\pm 0.0062$ ($D=4..14$, drifting to $1.3826\pm 0.0085$ for $D=6..14$; power-law $\chi^2/\mathrm{dof}=160.73$); `2610.30321v3` $16\times 16$ PBC pure fPEPS ($D=8..16$) favors exponential ($\chi^2/\mathrm{dof}=1.30$) over power law ($\chi^2/\mathrm{dof}=7.17$, $\Delta\mathrm{AICc}=+17.63$); $4\times L_y$ fits yield positive $a_L=+0.113\pm 0.024$ (SU) and $+0.213\pm 0.047$ (DMRG), with SU deficit $0.0137\text{–}0.0323$/site ($14.7\%\text{–}154.4\%$ of DMRG error). |
| Audit | `scripts/audit_literature.py` | `data/audit_report.json` | 13 dynamic `checked_by_calculation` entries (8 flagged, 5 consistent, zero hardcoded status booleans) + 19 `manual_reading_only` entries. |
| C++17 Cross-Check | `cpp/crosscheck.cpp` | `data/cpp_crosscheck.json` | Zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`): 64-pt GL, exact zero-field planar Ising PEPS, 100k restart MC + 10k Temple/quadratic/Weinstein fuzz checks, $2\times 2\times 2$ & 16-site $2\times 2\times 4$ ($\dim=12{,}870$) Heisenberg Lanczos, $2\times 4$ Hubbard Lanczos, and Sherman–Morrison GLS. |

## Reproduction

```bash
./verify.sh
```

`verify.sh` refuses `python3 -O` and `PYTHONOPTIMIZE=1` (exit code `2`), runs all five theorem scripts, the dynamic PDF audit, figure generation (`figures/*.png`), zero-warning ISO C++17 compilation and execution, `40/40` adversarial tamper and SHA-256 manifest checks (`scripts/test_tamper.py`), Markdown math/leak hygiene checks (`scripts/check_md_hygiene.py`), and enforces `PYC_COUNT=0`.

## Figures

- `figures/fig1_hubbard_scaling.png` — 2D Hubbard $U=8, t'=0, 1/8$-doped scaling (`4x16` OBC vs `16x16` PBC) and `SU` vs `DMRG` optimization deficit.
- `figures/fig2_heisenberg_3d_scaling.png` — 3D Coleman–Weinberg $\ln(2\pi\xi)-3/4$ correction and certified thermodynamic $e_0(\mathbb{Z}^3)$ bracket.
- `figures/fig3_temple_variance_cost.png` — Temple–Kato gapless breakdown ceiling $v_{\max}(L)$ and 3-level zero-variance extrapolation counterexamples.

## License & Provenance

- Code: Apache-2.0 (`LICENSE`). Text, proofs, and data: CC BY 4.0.
- Redacted `pc-trace/1` provenance log: `trace/events.jsonl`; chronological notes: `log.md`.
- Zero redistributed PDFs, `.tex` sources, or private files.
