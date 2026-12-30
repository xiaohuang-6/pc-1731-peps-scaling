# Research & Debugging Log — PC-1731

Chronological record of literature inspection, deleted unrelated search hits, caught bugs, and Slurm verification runs.

## Literature Screening & PDF Inspection

- Queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-1731`, `PC-001731`, and related PEPS keywords; reviewed `#4439` (`PCR-4439`, accepted Grade C), `#4880` (open review), and `#13783` (accepted 2026-12-29) to guarantee zero overlap.
- Downloaded primary open PDFs outside the repository (`cache/pdfs/`): `2208.02199`, `2405.01489`, `2407.11235`, `2610.30321`, `1406.2973`, `1508.00570`, `2602.22113`, `quant-ph/0611050`, `1803.08566`, `2102.03143`, `2102.06715`, `2302.04192`, `2407.15333`, `2511.01039`, `2006.15608`, and OpenAI's Sept 24, 2026 preprint.
- **Deleted unrelated search hits prior to extraction:** `arXiv:1812.06954` (Khan & Trivedi, superconductor-insulator transition) and `arXiv:1908.08011` (Choi et al., differential evolution).
- Rendered key equation, figure, and table pages via Ghostscript (`png16m`, up to 220 dpi) and visually inspected them before extracting any numerical values, including the five printed pure-fPEPS energies ($D=8,10,12,14,16$) from `arXiv:2610.30321v3` Fig. S9 and Table S4 (PDF pp. 27, 29).

## Caught & Fixed Bugs

1. **`prove_theorem_2.py` docstring escape:** `ast.parse` caught `SyntaxWarning: invalid escape sequence '\o'` in the Ising docstring; switched to raw docstring `r"""`.
2. **`cpp/crosscheck.cpp` unused variable:** removed unused `J_adj` in `exact_ising_peps_Z` so `-Wall -Wextra -Werror` passes cleanly.
3. **`prove_theorem_1.py` `d3_lsw_massive` Legendre constant:** caught missing $-h_s/2$ cancellation (wrote `A*s_sqrt + h_s*(1-s_inv) - 3` instead of `A*s_sqrt - h_s*s_inv - 3`); fixed and verified $g=0$ limit gives `0` identically.
4. **`prove_theorem_1.py` SU(2) tower count:** fixed $L = 2\cdot(2s) \to 4\cdot(2s)$ and analytic constant $1 - 2\ln 2 \to 1 - 3\ln 2$, matching exact $L=256$ calculation to `0.0104`.
5. **`prove_theorem_1.py` SymPy `coeff_mu4` (`job 64190612`):** fixed `* k**4` typo to `/ k**4` (`1/(8k^3)`).
6. **`prove_theorem_1.py` SymPy `asinh` series & constant:** `.rewrite(sp.log)` fixed `PoleError: Asymptotic expansion of asinh around [oo]`; SymPy corrected the mental constant `-1/32` (`-1/4`) to the true exact **`-3/32` (`-3/4`)** and verified subleading coefficient `+1/16`. Updated `make_figures.py` legend accordingly.
7. **`prove_theorem_1.py` `sp.diff(..., sp.log(t))` (`job 64191539`):** replaced with `-expr.coeff(sp.log(t))`.
8. **`prove_theorem_1.py` catastrophic cancellation in `mp.quad(..., [0, mp.inf])` (`job 64191689`):** un-rationalized $f_e$ lost 80 digits at $x\sim 10^{45}$ (error `3.65e+161`); rationalized $f_e$ and $f_m$ in both Python and C++17, cutting error to `2.51e-88` (Python) and `6.35e-16` (C++17).
9. **`prove_theorem_1.py` 2D LSW `K(cos² v)` endpoint blow-up (`job 64191870`):** replaced `mp.ellipk(cos^2 v)` with the cancellation-free identity $(2/\pi)K(\cos^2 v) = 1/\mathrm{AGM}(1,\sin v)$ using $v = e^{-u}$ near `0`, recovering `m0_2d = 0.30339803515716157`.
10. **`prove_theorem_3.py` Weinstein & ZVE (`job 64192101`):** checked `w_sig2` without assuming `E1 > E0` in SymPy; swapped mis-ordered ZVE counterexamples so Case A strictly overshoots below `0` (`-197/905 = -0.21768`) and Case B strictly undershoots above `0` (`+1394/29305 = +0.04757`).
11. **`prove_theorem_4.py` `best_ds` key & float-vs-Rational (`job 64193470`):** replaced `e0_bound` with `e0_Z3_lb` and float literals `-3.5, 0.5` with `sp.Rational(7,2), sp.Rational(1,2)`.
12. **`cpp/crosscheck.cpp` Hubbard Lanczos iterations (`job 64193595`):** `T27` caught residual `2.0e-4` (energy diff `1.28e-8` > `1e-10`) at `max_it = 90`; increased `max_it` to `180`.
13. **`prove_theorem_5.py` & `audit_literature.py` stale prose:** replaced stale "negative `a_L`" note with dynamic positive `a_L` summary (`SU +0.113`, `DMRG +0.213`), and computed `AUD-11` deficit ratio dynamically (`14.7%–154.4%` instead of hardcoded estimate).
14. **`make_figures.py` visual polish:** added `16x16` exponential curve to `fig1(a)` and moved `fig3(b)` legend to `lower right` to clear the `(0.09, 0.10)` marker.

## Verification Timeline

- `64190612` (`dbgPackH`): `prove_theorem_1.py` line 49 `coeff_mu4` catch.
- `64191539`: `prove_theorem_1.py` line 72 `sp.diff(..., log(t))` catch.
- `64191689`: `prove_theorem_1.py` line 105 `mp.quad` cancellation catch.
- `64191870`: `prove_theorem_1.py` line 385 `ellipk(1)` catch.
- `64192101` (`dbgPackK`): `T1` and `T2` passed; `prove_theorem_3.py` line 60 Weinstein `sqrt` sign catch.
- `64193470`: `T1`, `T2`, `T3` passed; `prove_theorem_4.py` `e0_bound` key catch.
- `64193595`: `T1`–`T5`, `audit_literature.py`, `make_figures.py`, zero-warning C++17, and `manifest.json` all passed; `T27` caught Hubbard Lanczos `max_it=90` residual.
- Subsequent build & remote `clean-clone` double-run determinism gate recorded in the GitHub issue submission.

## Revision 1 (`needs-changes` `#issuecomment-8215626152`)

Addressed all three review points on `#14787`:
1. **Temple–Kato smaller-root condition (`proof.md` Thm. 3a, `prove_theorem_3.py`, `prove_theorem_4.py`, `cpp/crosscheck.cpp`, `make_figures.py`):** separated the unconditional bound `delta <= v/(E1-E)` (`E < E1`) from the quadratic smaller-root form `delta <= delta_- <= 2v/Delta`, which requires both `4Lv <= Delta^2` and `E <= E0 + Delta/2` (`L*delta <= Delta/2`); added the exact `Fraction` and C++17 verification of the reviewer's counterexample `sqrt(0.1)|0> + sqrt(0.9)|1>` (`E0=0, E1=1, L=1, E=0.9, v=0.09, delta_-=0.1, delta_+=0.9, v/(E1-E)=0.9`), qualified the Chen `16x16`/`16x4` gap requirements, and recorded `temple_halfgap_valid`, `temple_disc_nonneg`, and rationalized `temple_quad_ub` along both Theorem 4 SVD curves.
2. **Zero-field planar Ising complexity framing (`proof.md` Thm. 2c, `prove_theorem_2.py`, `cpp/crosscheck.cpp`):** removed `#P`-hard conclusions for the `3x3` and `4x3` zero-field planar Ising examples, explicitly marking them as polynomial-time Kasteleyn–Fisher Pfaffian benchmarks (`is_hardness_instance: false`) and separating them from non-Pfaffian `#P`-complete PEPS contraction (`arXiv:quant-ph/0611050v2`).
3. **Edge-separator bound scope (`proof.md` Thm. 2a, `prove_theorem_2.py`):** restated the Loomis–Whitney inequality as a discrete graph edge-separator bound and restricted the `D^{Omega(L^{(d-1)/d})}` claim to the oblivious rooted binary dense contraction-tree model (proving balanced node `f* = min(|V(u)|, L-|V(u)|)/L in (1/3, 1/2]` attains its concave minimum at `f* = 1/2`), explicitly noting Section 2c zero-field planar Ising is a 2D counterexample to unrestricted algorithms.
4. **Regression tests & thread caps:** added `T37`–`T39` in `scripts/test_tamper.py` (`39/39` total), updated `T18` and `T28`, and added `BLIS`/`NUMEXPR`/`FLINT_NUM_THREADS=1` to `verify.sh` and `sbatch/*.sh`.

## Revision 2 (`needs-changes` `#issuecomment-8222311959`)

Fixed the missing factor of `2` for the two inequivalent Goldstone cones $\mathbf{k}=(0,\dots,0)$ and $\mathbf{k}=(\pi,\dots,\pi)$ in $[-\pi,\pi]^d$ across `scripts/prove_theorem_1.py`, `scripts/make_figures.py` (`fig2(a)`), `proof.md`, `README.md`, and `scripts/test_tamper.py` (`T11`, `T12`, plus new `T40` for `40/40` total):
- $d=2$: $\delta e_{\mathrm{int}}^{(2)}(\xi) = \frac{\sqrt{2}}{12\pi}\xi^{-3}$ (`0.0375131798`), $\delta m^{(2)}(\xi) = \frac{\sqrt{2}}{2\pi}\xi^{-1}$ (`0.2250790790`), verified directly against exact 2D massive lattice LSW elliptic integrals (`h_s=1e-5`: `0.03739544` / `0.22460836`, `0.31%` / `0.21%`).
- $d=3$: $\delta e_{\mathrm{int}}^{(3)}(\xi) = \frac{\sqrt{3}}{16\pi^2}\xi^{-4}[\ln(2\Lambda\xi)-\frac{3}{4}]$ (`0.0109683399`), $\delta m^{(3)}(\xi) = \frac{\sqrt{3}}{4\pi^2}\xi^{-2}[\ln(2\Lambda\xi)-\frac{1}{2}]$ (`0.0438733595`), verified against 3D massive lattice LSW (`h_s=0.02`: $\Lambda_{\mathrm{eff}}^{(e)}=1.694$, $\Lambda_{\mathrm{eff}}^{(m)}=1.697$, offset `-0.2517` vs `-0.25`); updated `d3_xi_scan_Lambda_pi` (`0.01246` to `0.06244`, `5.01x`).
- Corrected Rader–Läuchli (`arXiv:1803.08566v1`) citation in `proof.md` and `audit_literature.py` (`MAN-09`) from Eq. (17) to Eqs. (21)–(22), (24)–(25), distinguishing pinning-field LSW amplitudes from the smaller Casimir-inspired finite-$\xi$ iPEPS amplitudes.
