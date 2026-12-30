# Proof & Technical Report — PC-1731 (Partial Result)

**Problem:** [PC-1731 · Energy accuracy versus bond dimension for PEPS on Hubbard and Heisenberg lattices](https://openrsi.foundation/openrsi-physics/commons/p/PC-001731/) (`PC-001731`).

**Honest scope:** This work is a **partial result**. It does **not** prove or refute whether the required PEPS bond dimension $D$ and combined optimization + contraction runtime scale polynomially in $(L, 1/\delta)$ for both the doped 2D Hubbard model and the 3D cubic Heisenberg antiferromagnet.

## Prior Art Separation

| Prior issue | Scope | Overlap with this work |
| :--- | :--- | :--- |
| `#4439` (`PCR-4439`, Grade C) | Row-by-row boundary-MPS contraction error for fixed finite open PEPS given row error $\varepsilon$. | Zero (we do not re-prove boundary-MPS contraction bounds). |
| `#4880` (open review) | Ambiguity audit (couplings, BCs, sector, ladder vs square, estimator false-pass) and 8-site checks. | Builds directly on its definitions; beats its $-3.5$ cube ansatz (`-4.0` / `-4.05095`), extends to $2\times 4$ entanglement/SVD curves, 16-site $2\times 2\times 4$, and thermodynamic $\mathbb{Z}^3$ bounds. |
| `#13783` (accepted 2026-12-29) | Constructive cluster-expansion trial states with $\log D = O(1/\delta)$ uniformly in $L$ and cost $\mathrm{poly}(L)\exp(O(\delta^{-d}))$. | Zero (we test the `#13783` $C/\ln D$ class empirically in Theorem 5 and prove complementary Goldstone, complexity, variance, and benchmark theorems). |

## Theorem 1 — Goldstone Spin-Wave Scaling ($d=2,3$), 3D Coleman–Weinberg Logarithm, and SU(2) Tower Entanglement

**Script:** `scripts/prove_theorem_1.py` · **Output:** `data/results_t1.json`

### 1a. Massive-magnon internal-energy shift (pointwise $O(\mu^2)$ cancellation and 2-cone multiplicity)

Consider the spin-$1/2$ antiferromagnetic Heisenberg model $H = \sum_{\langle ij\rangle} \mathbf{S}_i\cdot\mathbf{S}_j$ on $\mathbb{Z}^d$ ($d=2,3$) with a staggered pinning field $-h_s\sum_i (-1)^i S_i^z$ (which captures the symmetry breaking induced by a finite-$D$ iPEPS with correlation length $\xi = 1/\mu$). In Holstein–Primakoff linear spin-wave theory (LSW), $A_{\mathbf{k}} = d + h_s$, $B_{\mathbf{k}} = d\gamma_{\mathbf{k}}$ with $\gamma_{\mathbf{k}} = \frac{1}{d}\sum_{a=1}^d \cos k_a$, and $\omega_{\mathbf{k}} = \sqrt{A_{\mathbf{k}}^2 - B_{\mathbf{k}}^2}$. On the bipartite hypercubic lattice, the Brillouin-zone sum $\frac{1}{2}\int_{[-\pi,\pi]^d}\frac{d^d k}{(2\pi)^d}$ contains **two** inequivalent gapless Goldstone points, $\mathbf{k} = (0,\dots,0)$ and $\mathbf{k} = (\pi,\dots,\pi)$ (which contribute identically since $\gamma_{(\pi,\dots,\pi)-\mathbf{k}} = -\gamma_{\mathbf{k}}$ leaves $\gamma_{\mathbf{k}}^2$ invariant), multiplying the factor $\frac{1}{2}$ by `2` for a net multiplicity of **`1`**. Near either cone, $\omega_{\mathbf{k}} \approx c\sqrt{k^2 + \mu^2}$ with $c = \sqrt{d}$ and $\mu = \sqrt{2h_s + h_s^2/d} \approx \sqrt{2h_s}$.

The expectation value of the *unperturbed* Hamiltonian in the LSW ground state of $H(h_s)$ is given by the Legendre transform $e_{\mathrm{int}}(h_s) = e_{\mathrm{LSW}}(h_s) + h_s m_{\mathrm{LSW}}(h_s)$. In the continuum limit ($\hbar = a = 1$), the excess integrand relative to $h_s = 0$ is

$$f_e(k,\mu) = \frac{k^2 + \mu^2/2}{\sqrt{k^2 + \mu^2}} - k = \frac{\mu^4/4}{\sqrt{k^2+\mu^2}\bigl(k^2+\mu^2/2+k\sqrt{k^2+\mu^2}\bigr)} > 0.$$

SymPy confirms both exact positivity (numerator squared difference equals $\mu^4/4$) and **exact pointwise cancellation of the $O(\mu^2)$ term** as $\mu/k \to 0$: $f_e(k,\mu) = \frac{\mu^4}{8k^3} + O(\mu^6/k^5)$, and exact equivalence to the Legendre transform $I_{\mathrm{eff}} - \frac{\mu}{2}\partial_\mu I_{\mathrm{eff}}$ (residual `0`). Summing over both Goldstone cones ($2 \times \frac{1}{2} = 1$) and evaluating the radial integrals yields:

- **$d = 2$ (UV-finite, no logarithm):** $\int_0^\infty k f_e(k,\mu)\,dk = \mu^3/6$ exactly (80-dps `mpmath` cancellation-free error `2.51e-88`; C++17 64-pt Gauss–Legendre relative error `6.35e-16`), giving
  $$\delta e_{\mathrm{int}}^{(2)}(\xi) = \frac{\sqrt{2}}{12\pi}\,\xi^{-3} \approx 0.03751317983987942\,\xi^{-3}, \qquad \delta m^{(2)}(\xi) = \frac{\sqrt{2}}{2\pi}\,\xi^{-1} \approx 0.22507907903927652\,\xi^{-1}.$$
  Direct comparison with the exact 2D massive lattice LSW elliptic integrals confirms both 2-cone prefactors: at $h_s = 10^{-5}$ ($\mu = 0.004472$), $\delta e_{\mathrm{int}}/\mu^3 = 0.03739544$ (`0.31%` from $\sqrt{2}/(12\pi)$) and $\delta m/\mu = 0.22460836$ (`0.21%` from $\sqrt{2}/(2\pi)$). These share the $\xi^{-3}$ and $\xi^{-1}$ power laws and positive excess signs of Rader–Läuchli (`arXiv:1803.08566v1`, Eqs. (21)–(22), (24)–(25): $\alpha_{\mathrm{iPEPS}}^{\mathrm{NLSM}} \approx -0.0029$, $\mu_{\mathrm{iPEPS}}^{\mathrm{NLSM}} \approx +0.045$ at $N=3$), while reflecting a different mechanism (uniform staggered pinning field vs finite-$\xi$ iPEPS optimization): using LSW $v=\sqrt{2}$, $\rho_s=1/4$, the pinning-field amplitudes are larger ($0.03751$ vs $-\alpha_{\mathrm{iPEPS}}^{\mathrm{NLSM}} v \approx 0.00410$ in energy, and $2\delta m^{(2)}/m_0^{\mathrm{LSW}} \approx 1.484\,\xi^{-1}$ vs $\mu_{\mathrm{iPEPS}}^{\mathrm{NLSM}}(v/\rho_s)\,\xi^{-1} \approx 0.255\,\xi^{-1}$ in $m^2/m_0^2$).
- **$d = 3$ (Coleman–Weinberg logarithm):** using `.rewrite(sp.log)` to evaluate the asymptotic expansion around $t = \mu/\Lambda \to 0$,
  $$\int_0^\Lambda k^2 f_e(k,\mu)\,dk = \frac{\mu^4}{8}\Bigl[\ln\!\frac{2\Lambda}{\mu} - \frac{3}{4}\Bigr] + \frac{\mu^6}{16\Lambda^2} + O(\mu^8/\Lambda^4),$$
  $$\int_0^\Lambda k^2 \Bigl(\frac{1}{k} - \frac{1}{\sqrt{k^2+\mu^2}}\Bigr)dk = \frac{\mu^2}{2}\Bigl[\ln\!\frac{2\Lambda}{\mu} - \frac{1}{2}\Bigr] + \frac{3\mu^4}{16\Lambda^2} + O(\mu^6/\Lambda^4).$$
  Both match 80-dps `mpmath` quadrature to `1.72e-82` and `3.45e-82`. Including the 2-cone $d=3$ phase-space factor $2 \cdot \frac{1}{2} \cdot \frac{\sqrt{3}}{2\pi^2} = \frac{\sqrt{3}}{2\pi^2}$, the leading singular corrections carry a multiplicative **$\ln(2\Lambda\xi)$** factor:
  $$\delta e_{\mathrm{int}}^{(3)}(\xi) = \frac{\sqrt{3}}{16\pi^2}\,\xi^{-4}\Bigl[\ln(2\Lambda\xi) - \frac{3}{4}\Bigr] + O(\xi^{-6}), \qquad \delta m^{(3)}(\xi) = \frac{\sqrt{3}}{4\pi^2}\,\xi^{-2}\Bigl[\ln(2\Lambda\xi) - \frac{1}{2}\Bigr] + O(\xi^{-4}),$$
  with $\frac{\sqrt{3}}{16\pi^2} = 0.010968339871971604 \pm 6.33\times 10^{-83}$ and $\frac{\sqrt{3}}{4\pi^2} = 0.043873359487886414 \pm 2.53\times 10^{-82}$ (`python-flint` Arb). Direct comparison with the 3D massive lattice LSW moment series confirms both 2-cone prefactors: at $h_s = 0.02$ ($\xi = 4.992$), both channels extract the same effective UV cutoff ($\Lambda_{\mathrm{eff}}^{(e)} = 1.694$, $\Lambda_{\mathrm{eff}}^{(m)} = 1.697$), and the normalized difference $\delta e/(p_{e,3}\mu^4) - \delta m/(p_{m,3}\mu^2) = -0.2517$ matches the exact offset $(-3/4) - (-1/2) = -0.25$ (whereas omitting the second cone yielded drifting cutoffs `13.5` and `17.4`). Across $\xi \in [1, 100]$ at $\Lambda = \pi$, $\xi^4 \delta e_{\mathrm{sing}}(\xi)$ grows monotonically by **5.01×** (`0.01246` to `0.06244`), explaining why the pure power-law fits of Lukin & Sotnikov (`arXiv:2405.01489v2`, Eqs. (2)–(3)) omit a slow logarithmic factor (distinct from finite-torus Casimir scaling, which has no logarithm in $3+1$D).

### 1b. Exact lattice linear spin-wave integrals ($d=2, 3$)

Using the exact cancellation-free elliptic identity $\frac{2}{\pi} K(\cos^2 v) = 1/\mathrm{AGM}(1,\sin v)$ with $v = e^{-u}$ near $0$, the exact $d=2$ square-lattice LSW values are $e_0^{\mathrm{LSW}} = -0.6579474209528261$ and $m_0^{\mathrm{LSW}} = 0.30339803515716157$ ($\Delta m = 0.19660196484283843$), matching our 180-term Hurwitz-zeta tail-corrected moment series to `1.03e-8` in energy and `9.25e-6` in magnetization. In $d=3$ ($N=240$ moments, saddle-point ratio `0.9984`), we obtain $e_0^{\mathrm{LSW}}(\mathbb{Z}^3) = -0.8957370059258425$ (stability `1.72e-11`), $m_0^{\mathrm{LSW}} = 0.4216420081332149$ (stability `8.47e-7`), and $(m_0^{\mathrm{LSW}})^2 = 0.17778198302261006$ (within `-0.000818` of QMC `0.1786(4)` in `2405.01489`). For $h_s > 0$, the geometrically convergent massive LSW series gives exact unperturbed energies $e_{\mathrm{int}}(h_s)$ across $\xi \in [0.655, 4.992]$.

### 1c. Exact SU(2)-projected Néel singlet entanglement (Anderson tower)

For a balanced bipartition $A \cup B$ with $2s$ spins on each sublattice of $A$ and $B$ ($|A|=2\cdot(2s)$, $L=4\cdot(2s)$), coupling $|s,+s\rangle_{A_1}\otimes|s,-s\rangle_{A_2}$ yields Clebsch–Gordan weights $w(j) = (2j+1)\frac{(2s)!^2}{(2s-j)!(2s+j+1)!}$. Projecting onto global $S=0$ yields exact sector probabilities $p(j) = [w(j)^2/(2j+1)]/Z_s$ (each with degeneracy $2j+1$), verified explicitly at $L=4$ ($Z=1/3, p(0)=3/4, p(1)=1/4$). In the large-$L$ Gaussian limit ($N = 2s = L/4$),

$$S_{\mathrm{vN}}(L) = \ln L + (1 - 3\ln 2) + o(1), \qquad 1 - 3\ln 2 = -1.079441541679836,$$

matching exact calculation at $L=256$ (`S_vN - ln L = -1.069071`, residual `+0.01037`). Because a PEPS of bond dimension $D$ supports entropy up to $|\partial A|\ln D = L^{(d-1)/d}\ln D$, this $\ln L$ tower-of-states contribution imposes only an $O((\ln L)/L^{(d-1)/d})$ correction to $\ln D$ for $d\ge 2$ — unlike $d=1$, it does **not** force $D$ to diverge polynomially with $L$.

![3D Coleman–Weinberg log factor and thermodynamic cubic Heisenberg bounds](figures/fig2_heisenberg_3d_scaling.png)

## Theorem 2 — Loomis–Whitney 3D Separator Bounds, Contraction Cost Matrix, and Zero-Field Planar Ising $D=2$ PEPS Benchmark

**Script:** `scripts/prove_theorem_2.py` · **Output:** `data/results_t2.json`

### 2a. Discrete graph edge-separator lower bounds and oblivious contraction-tree model

For any $S \subseteq [\ell]^d$ with $|S| = k = f\ell^d$, the Loomis–Whitney inequality implies $|P_1|\cdots|P_d| \ge k^{d-1}$. At most $k/\ell$ axis-parallel lines lie entirely inside $S$, so each remaining line in $P_a$ crosses $\partial_E S$ at least once:

$$|\partial_E S| \ge d k^{(d-1)/d} - \frac{d k}{\ell} = g_d(f)\,\ell^{d-1}, \qquad g_d(f) = d f^{(d-1)/d} - d f.$$

This is a **graph edge-separator inequality**, *not* a lower bound over all exact PEPS contraction algorithms (the Section 2c zero-field planar Ising norm is an explicit 2D counterexample computable in $\mathrm{poly}(L)$ time via Kasteleyn–Fisher Pfaffians). It *does* yield an exact intermediate-tensor lower bound in the **oblivious rooted binary dense contraction-tree model**: leaves are the vertices of $G = [\ell]^d$, each internal node contracts two subnetworks into a dense tensor indexed by all cut edges, and virtual bonds of dimension $D$ are treated as algebraically generic (no cancellation, Pfaffian/matchgate rewrite, or low-rank factorization). Walking from the root to the larger child until $|V(u)| \le 2L/3$ finds a node $u$ with $|V(u)|/L \in (1/3, 2/3]$. Applying Loomis–Whitney to the smaller side $S^* = \arg\min(|V(u)|, L - |V(u)|)$ gives $f^* = |S^*|/L \in (1/3, 1/2]$ and $|\partial_E V(u)| = |\partial_E S^*| \ge g_d(f^*)\ell^{d-1}$. Since $g_d$ is strictly concave ($g_d'' < 0$) and $g_d(1/3) > g_d(1/2)$ for $d = 2, 3$ ($0.4880 > 0.4142$ in $d=2$; $0.4423 > 0.3899$ in $d=3$), the minimum on $[1/3, 1/2]$ is attained at $f^* = 1/2$:

- **$d = 2$ ($L = \ell^2$, $f^* = 1/2$):** $|\partial_E V(u)| \ge (\sqrt{2}-1)\sqrt{L} = 0.414214\sqrt{L}$, forcing an oblivious dense intermediate tensor of $D^{\Omega(L^{1/2})}$ entries (contrasting with fixed-width ladders $L_x = \mathrm{const}$, cut $\Theta(L_x)$, tensor $D^{\Theta(L_x)} = \mathrm{poly}(D)$).
- **$d = 3$ ($L = \ell^3$, $f^* = 1/2$):** $|\partial_E V(u)| \ge (3\cdot 2^{-2/3} - \frac{3}{2})L^{2/3} = 0.389882 L^{2/3}$ (with $g_3$ peaking at $f = 8/27$, coeff $4/9$), forcing an oblivious dense intermediate tensor of $D^{\Omega(L^{2/3})}$ entries. Verified exhaustively across all $254$ proper nonempty subsets of $2\times 2\times 2$ (exact balanced min cut `4`) and structured slabs/balls/octants/checkerboards for $\ell = 3,4,5,6$.

### 2b. Reconciled FLOP and $(L, 1/\delta)$ exponent matrix

Under $T \sim L^r D^q$ and $\delta = C L^a D^{-b}$, total cost scales as $T(L,\delta) = \Theta\bigl(L^{r + aq/b}\delta^{-q/b}\bigr)$. Exact SymPy substitutions establish:

| Algorithm (source) | Stated scaling | $\chi$ rule | Exact leading term | $\alpha_\delta = q/b$ | $\alpha_L(a)$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Chan `2407.11235` Fig. 4(a) ($J_1$-$J_2$) | $O(LD^6)$ | $\chi\sim D$ | $LD^6$ | $1.5$ ($b=4$) | $1 + 3a/2$ |
| Chan `2407.11235` Fig. 4(b) (Hubbard) | $O(LD^6)$ | $\chi\sim D$ | $LD^6$ | $4.0$ ($b=1.5$) | $1 + 4a$ |
| Lee+ `2208.02199` S6.2 (PEPS-VMC) | $O(L_x^2L_y^2\chi^2D^4)$ | $\chi=3D$ | **$9L^2D^6$** | $4.0$ ($b=1.5$) | **$2 + 4a$** |
| Lee+ `2208.02199` S6.1 (PEPS-DMRG) | $O(L^2\chi^2D^4)$ | $\chi=2D^2$ | $4L^2D^8$ | $5.33$ ($b=1.5$) | $2 + 16a/3$ |
| Chen+ `2610.30321v3` VI.A (cluster, $2L$ bonds) | $O(LD^3\chi^3)$ | $\chi\sim D$ | $LD^6$ | $3.0$ ($b=2$) | $1 + 3a$ |
| Chen+ `2610.30321v3` VI.A (full, $2L$ bonds) | $O(LD^5\chi^3)$ | $\chi\sim D$ | $LD^8$ ($256\times$ at $D=16$) | $4.0$ ($b=2$) | $1 + 4a$ |
| Lukin–Sotnikov `2405.01489` (3D CTMRG) | $\chi^3D^3\chi_b^3 + \chi^2(D^6+D^2\chi_b^4)$ | $\chi_b=2D,\ \chi=4D^2$ | **$512D^{12}+272D^{10}$** | $6.0$ ($b=2$) | $6a$ (iPEPS) |

Note the **factor-of-$L$ mismatch** between Chan (`2407.11235`, $O(LD^6)$) and Lee+ (`2208.02199` SI S6.2, $O(L_x^2L_y^2\chi^2D^4) = O(L^2D^6)$). In `2610.30321v3` Table S3 (`D=\chi=4`, $8^2\text{–}64^2$), log-log single-amplitude fits give $N^{0.920}$ (fPEPS) vs $N^{2.421}$ (determinant); one VMC step requires $2N\text{–}4N$ amplitudes per sample without environment reuse. In 3D cubic Heisenberg under $\delta\sim\xi^{-4}$ and $\xi\sim D^{\kappa_\xi}$, $T\sim \delta^{-3/\kappa_\xi}$ — e.g. $O(\delta^{-12})$ for $\kappa_\xi=0.25$ and $O(\delta^{-6})$ for $\kappa_\xi=0.5$.

### 2c. Exact real $D=2$ PEPS encoding of the zero-field planar Ising partition function (Kasteleyn–Fisher polynomial-time benchmark)

Setting $|\Psi\rangle = \sum_{s\in\{\pm 1\}^V}\bigl[\prod_{e=(i,j)}\exp((\beta/2)J_e s_i s_j)\bigr]|s\rangle$ gives an exact real $D=2, d=2$ PEPS for arbitrary signed couplings $J_e \in \{+1,-1\}$ with $\langle\Psi|\Psi\rangle = Z_{\mathrm{Ising}}(G, \{J_e\}, \beta)$. Exact `Fraction` transfer-matrix contraction matches brute force identically (`0` residual) on a frustrated $3\times 3$ zero-field planar Ising instance ($r=2$, $Z = 1263187723553/262144$, $E_{\min}=-10$, degeneracy `4`, $\langle\sigma_z(0,0)\rangle=0$) and a frustrated $4\times 3$ zero-field planar Ising instance ($r=3/2$, $Z = 14642262154465650600084997/21322716022447276032$), cross-checked independently in C++17. Crucially, these examples do **not** show that small-$D$ PEPS contraction is `#P`-hard: any zero-field planar Ising partition function (even with arbitrary signed $J_e \in \{+1,-1\}$) is computable in **polynomial time** via Kasteleyn–Fisher Pfaffian methods (1961, 1966). Here they serve strictly as exact algebraic verification benchmarks and as an explicit 2D counterexample showing why the Section 2a edge-separator inequality cannot lower-bound unrestricted exact algorithms. Worst-case `#P`-completeness of general PEPS contraction (`arXiv:quant-ph/0611050v2`) instead requires non-Pfaffian instances (e.g., longitudinal fields, non-planar 3D graphs, or postselected gadgets).

## Theorem 3 — Variance-to-Energy Bounds, Zero-Variance Counterexamples, Fidelity Sandwich, and VMC Sampling Bias

**Script:** `scripts/prove_theorem_3.py` · **Output:** `data/results_t3.json`

### 3a. Weinstein and Temple–Kato bounds and gapless breakdown

For any normalized state $|\psi\rangle$ with $E = \langle H\rangle$ and $\sigma^2 = \langle H^2\rangle - E^2 = Lv$, Weinstein gives $\min_k|E - E_k|\le \sigma$ (equality at $(|0\rangle+|1\rangle)/\sqrt{2}$, verified algebraically). When $E < E_1 = E_0 + \Delta$, positivity of $(H-E_0)(H-E_1)$ yields $\sigma^2 + (E-E_0)(E-E_1)\ge 0$, which gives the **unconditional** Temple–Kato bound:

$$\delta = \frac{E - E_0}{L} \le \frac{v}{E_1 - E} \qquad (E < E_1).$$

Writing $\sigma^2 + (E-E_0)(E-E_1) \ge 0$ in terms of $\delta = (E-E_0)/L$ gives the quadratic inequality $L\delta^2 - \Delta\delta + v \ge 0$. For $4Lv \le \Delta^2$, this factors as $L(\delta - \delta_-)(\delta - \delta_+) \ge 0$, which holds on **either** $\delta \le \delta_-$ **or** $\delta \ge \delta_+$. Therefore $E < E_1$ and $4Lv \le \Delta^2$ alone do **not** select the smaller root: the upper-branch state $|\psi\rangle = \sqrt{0.1}|0\rangle + \sqrt{0.9}|1\rangle$ with $E_0 = 0, E_1 = 1, L = 1, \Delta = 1$ has $E = 0.9 < 1$, $v = 0.09$, $4Lv = 0.36 \le 1$, $\delta_- = 0.1$, and $\delta_+ = 0.9$, so $E - E_0 = 0.9$ violates $\delta_-$ (while satisfying the unconditional bound $v/(E_1 - E) = 0.9$). Adding an upper-branch-excluding condition such as **$E \le E_0 + \Delta/2$** (equivalently $L\delta \le \Delta/2$, which excludes $\delta > \delta_+$ and equals $\delta_- = \delta_+$ at $4Lv = \Delta^2$) selects the smaller root:

$$\delta \le \delta_- = \frac{\Delta - \sqrt{\Delta^2 - 4Lv}}{2L} = \frac{2v}{\Delta + \sqrt{\Delta^2 - 4Lv}} \le \frac{2v}{\Delta} \qquad \bigl(4Lv \le \Delta^2 \ \text{and}\ E \le E_0 + \Delta/2\bigr).$$

Equality holds identically in any 2-level system with $E \le E_0 + \Delta/2$ (SymPy factorization residual `0`, equality residual `0`). When $\Delta = c L^{-z/d}$, the discriminant condition $4Lv \le \Delta^2$ requires $v \le v_{\max} = \Delta^2/(4L) \sim L^{-(1+2z/d)}$ (falling to $2.33\times 10^{-10}$ at $L=1024$ for Anderson-tower $z/d=1$). On `2610.30321v3` Table S4's best $16\times 16$ PBC state (`NN-GPEPS` $N_v=4$, $L=256$, $v = \sigma^2/N = 0.01287$), total $\sigma = 1.8151$, so the smaller-root Temple certificate requires **both** $\Delta \ge 3.6303$ **and** $E \le E_0 + \Delta/2$ — far exceeding any realistic gap on a 256-site doped Hubbard lattice. On $16\times 4$ (`NN-fPEPS`, $L=64$, $v=0.00555$), $\sigma = 0.5960$ and the corresponding requirement is $\Delta \ge 1.1920$ and $E \le E_0 + \Delta/2$.

### 3b. Exact 3-level counterexamples to zero-variance extrapolation

For any state $|\psi\rangle = c_0|0\rangle + \sqrt{1-c_0^2}|\psi_\perp\rangle$, the secant slope to $(0, E_0)$ satisfies $\Delta E/\sigma^2 = 1/(E_{\mathrm{eff}} - \Delta E)$ with $E_{\mathrm{eff}} = \langle\psi_\perp|(H-E_0)^2|\psi_\perp\rangle/\langle\psi_\perp|H-E_0|\psi_\perp\rangle \in [E_1, E_2]$. Linear extrapolation between states $a \to b$ (with $E_b < E_a$ and $\sigma_b^2 < \sigma_a^2$) satisfies $E_{\mathrm{ext}} - E_0 = \frac{v_a v_b}{v_a - v_b}(E_b/v_b - E_a/v_a)$. On a 3-level system $(E_0, E_1, E_2) = (0, 1, 8)$:

- **Case A (strict overshoot below $E_0$):** $a=(p_1=\tfrac{1}{10}, p_2=0)$ ($E=0.10, \sigma^2=0.09$) $\to$ $b=(p_1=0, p_2=\tfrac{1}{1000})$ ($E=0.008, \sigma^2=0.063936$) yields $E_{\mathrm{ext}} = -197/905 \approx -0.21768 < 0$.
- **Case B (strict undershoot above $E_0$):** $a=(p_1=0, p_2=\tfrac{1}{100})$ ($E=0.08, \sigma^2=0.6336$) $\to$ $b=(p_1=\tfrac{1}{20}, p_2=0)$ ($E=0.05, \sigma^2=0.0475$) yields $E_{\mathrm{ext}} = +1394/29305 \approx +0.04757 > 0$.

Thus linear zero-variance extrapolation (`2610.30321v3` Sec. VII.A, Fig. S11) is **not** a certified lower or upper bound.

### 3c. Fidelity-to-energy sandwich and OpenAI (Sept 2026) Theorem 1.1

From $\varepsilon = \min_\theta\|\psi - e^{i\theta}\Omega\|$, we have $1 - F = \varepsilon^2 - \varepsilon^4/4 \le \varepsilon^2$ and $\Delta(1-F) \le E - E_0 \le (E_{\max}-E_0)(1-F)$. OpenAI's Sept 24, 2026 Theorem 1.1 guarantees a PEPS of bond dimension $D \le C\ell^c$ with $\varepsilon \le \ell^{-1}$ on an $\ell\times\ell$ open square grid ($N=\ell^2$, $\|h_v\|,\|h_e\|\le J$, unique gapped ground state). Using $\|H\| \le J(3\ell^2-2\ell)$, this yields $E - E_0 \le 6J$ (total) and $\delta \le 2J(3\ell-2)/\ell^3 \le 6J/N$ (`0.022439 J` at $\ell=16$, `0.005736 J` at $\ell=32$). Its unique-gap hypothesis excludes the gapless 3D Néel Heisenberg model, and it leaves finding and contracting the tensors unresolved.

### 3d. VMC sample complexity and $R$-restart extreme-value bias

By Chebyshev, achieving per-site statistical error $\delta_{\mathrm{stat}}$ with failure probability $\eta$ requires $M \ge v/(L\delta_{\mathrm{stat}}^2\eta)$ independent samples. On `2610.30321v3` $16\times 16$ NN-GPEPS ($L=256, v=0.01287$), a single batch of $N_s=8{,}192$ gives i.i.d. standard error $7.83\times 10^{-5}$ vs the reported $1.1\times 10^{-5}$ (implied effective sample ratio $50.7\times$, consistent with averaging over final optimization iterations). Selecting the minimum of $R$ independent noisy restarts introduces a downward bias $E[\min_{1..R} Z_i] \ge -\sqrt{2\ln R}$ (exact 80-dps `mpmath`: `-1.5388` at $R=10$, `-2.5076` at $R=100$, `-3.2414` at $R=1000$; 100k C++17 MC at $R=100$: `-2.5083`).

![Temple–Kato gapless breakdown and zero-variance extrapolation counterexamples](figures/fig3_temple_variance_cost.png)

## Theorem 4 — Certified 3D Cubic Heisenberg Bounds, $2\times 2\times 2$ / $2\times 2\times 4$ Cubes, and $2\times 4$ Hubbard Entanglement/SVD Curves

**Script:** `scripts/prove_theorem_4.py` · **Output:** `data/results_t4.json`

### 4a. Thermodynamic $e_0(\mathbb{Z}^3)$ certified bracket

- **Lower bounds:** single bond $-9/4 = -2.25$; $2\times 2\times 2$ cube$/4 = -1.20502234$; 12-site double-star ($a+10b=1$, optimal $a=0.165, b=0.0835$) $= -1.0000058$; **7-site vertex star $= -1$ exact** (tightest of the four).
- **QMC reference (`2405.01489`):** $-0.902325(11)$.
- **Variational upper bounds:** $D=1$ Néel $-3/4 = -0.750$; exact $D=2$ dimer product ($\sin 2\theta = 1/5$) $-31/40 = -0.775$; disjoint $2\times 2$-square mean-field $-0.800049$ ($m=0.4795$); disjoint $2\times 2\times 2$-cube mean-field $-0.825316$ ($m=0.4683$).

### 4b. Finite 3D Heisenberg cubes ($2\times 2\times 2$ and 16-site $2\times 2\times 4$)

Fraction-free Bareiss LDL$^T$ confirms $-7712143/1600000 < E_0 < -2410044687/500000000$ (`-4.820089375 < E_0 < -4.820089374`, reproducing `#4880`), with numerical $E_0 = -4.82008937437479$, $S_z=0$ gap $0.820089$, and central-face ($2\times 2 \mid 2\times 2$) entropy $S_{\mathrm{vN}} = 1.213702$, $S_2 = 0.723852$. A product of two $2\times 2$ face singlets (Schmidt rank $4$ across the 2-bond face cut, i.e. $D=2$/bond, $D=1$ between faces) achieves $E = -4.000000$ exactly (beating `#4880`'s $-3.5$ by $0.500$), and Néel-biased face states reach $E = -4.05094591$ ($m = 0.3001$). C++17 sparse Lanczos also computes the open 16-site $2\times 2\times 4$ prism ($\dim=12{,}870$, 28 bonds): $E_0 = -10.2642896209787$ ($E_0/L = -0.6415181013$), residual `1.23e-13`.

### 4c. Exact $2\times 4$ Hubbard entanglement and SVD energy curves

For $t=1$, open $2\times 4$ boundaries, central cut $2\times 2 \mid 2\times 2$:
- Half-filled $(4\uparrow, 4\downarrow, t'=0, \dim=4{,}900)$: $S_{\mathrm{vN}}$ falls monotonically from `2.7726` ($U=0$) to `1.9590` ($U=4$) to `1.0794` ($U=8$, Mott localization).
- $1/8$-doped $(4\uparrow, 3\downarrow, t'=-0.2, \dim=3{,}920)$: $S_{\mathrm{vN}}$ drops much more gently from `2.4927` ($U=0$) to `2.3987` ($U=4$) to `2.2688` ($U=8$, $E_0 = -4.371577570583$, gap `0.09934`) to `2.2091` ($U=12$) — over **$2.1\times$ larger** than half-filling at $U=8$!
- SVD truncation at $U=8, t'=-0.2, (4\uparrow, 3\downarrow)$ ($E_0 = -4.371578, E_1 = -4.272235, \Delta = 0.099343$, midpoint $-4.321906$) is non-monotonic at small cut rank (`chi_cut=1`: $\delta=0.1268$; `chi_cut=2`: $\delta=0.1325$) because SVD optimizes $L^2$ error rather than energy, then falls below $E_0 + \Delta/2$ starting at $\chi=32$ ($\delta = 1.24\times 10^{-3}$, unconditional Temple $v/(E_1-E) = 0.169$, while $4\sigma^2 = 0.483 > \Delta^2 = 0.00987$), $\chi=64$ ($\delta = 2.64\times 10^{-5}$, unconditional UB `4.10e-3`, $4\sigma^2 = 0.0130 > \Delta^2$), and $\chi=128$ ($\delta = 1.99\times 10^{-8}$, where **both** $E \le E_0 + \Delta/2$ and $4\sigma^2 = 1.32\times 10^{-5} \le \Delta^2$ hold: unconditional UB `4.165e-6`, quadratic smaller-root $\delta_- = 4.167\times 10^{-6}$, the unconditional form being tighter whenever higher states $E_2 > E_1$ pull $E$ below $E_0 + \delta_-$). On the $2\times 2\times 2$ cube SVD curve ($\Delta = 0.820089$), $\chi=1,2,3$ lie above $E_0 + \Delta/2$ and $\chi=4,6,8,12$ satisfy $E \le E_0 + \Delta/2$ with $4\sigma^2 > \Delta^2$; only full rank $\chi=16$ satisfies both. Particle-number conservation across every truncation passes `< 1e-11`.

## Theorem 5 — Statistical Model Selection, Correlated-Error Bootstrap, and Optimization Deficit

**Script:** `scripts/prove_theorem_5.py` · **Output:** `data/results_t5.json`

Using exact correlated generalized least squares $\Sigma_{ij} = \delta_{ij}\sigma_D^2 + \sigma_{\mathrm{ref}}^2$ and 5,000-trial parametric bootstrap on verbatim primary-PDF values (zero digitized dots):

### Dataset A — Lee+ (`2208.02199v3` Table S4/S5), $4\times 16$ OBC, $U=8, t'=0, 1/8$ doped, PEPS-VMC vs $-0.68555(5)$

- **Full range $D\in\{4,6,8,10,12,14\}$:** power-law $\beta = 1.5466 \pm 0.0062$ (95% CI $[1.535, 1.559]$), **$\chi^2/\mathrm{dof} = 160.73$** (`AICc=650.9`); pure exponential `1450.77`; `log_free` ($C/(\ln D)^{2.83}$) `73.68` (`AICc=302.7`); `#13783` class `C/ln D` **`8385.44`** (`chi2=41927.18`, matched by C++17 Sherman–Morrison to `< 1e-8`).
- **Excluding $D=4$ ($D\in\{6..14\}$):** $\beta$ drops significantly to **`1.3826 ± 0.0085`** (95% CI $[1.366, 1.400]$), while stretched exponential ($a=0.845, \gamma=0.527$) reaches $\chi^2/\mathrm{dof} = 3.89$. All 2-parameter models are rejected at printed MC errors because stripe/commensurability fluctuations exceed $10^{-4}$/site.

### Dataset B — Chen+ (`2610.30321v3` Fig. S9 & Table S4, Dec 2026), $16\times 16$ PBC, $U=8, t'=0, 1/8$ doped, pure fPEPS ($D\in\{8,10,12,14,16\}$)

- **B1 vs rigorous variational upper bound `NN-GPEPS` ($N_v=4$) `-0.760115(11)`:** power-law $\beta = 1.6034 \pm 0.0227$ ($\chi^2/\mathrm{dof} = 7.17$, `AICc=31.52`); **pure exponential $\chi^2/\mathrm{dof} = 1.30$** (`AICc=13.89`, $\Delta\mathrm{AICc} = -17.63$ better than power law!); `log_free` `10.87`; `C/ln D` `813.23`.
- **B2 vs extrapolated `NN-GPEPS` `-0.7622(7)`:** power-law $\beta = 1.4499 \pm 0.0435$ ($\chi^2/\mathrm{dof} = 5.77$, `AICc=27.31`); **pure exponential $\chi^2/\mathrm{dof} = 0.69$** (`AICc=12.06`, $\Delta\mathrm{AICc} = -15.25$).
- **Crucial caveat:** with only 5 points and larger uncertainties at $D=12\text{–}16$ (`0.00068–0.0015`), the $16\times 16$ PBC fit cannot prove asymptotic exponential decay — its downward log-log curvature contrasts sharply with the upward curvature of $4\times 16$ OBC (`Dataset A`), underscoring strong finite-$D$, geometry, and optimizer dependence.

### Dataset C — Size scaling & optimization deficit (`2208.02199v3` Table S4/S5, $4\times 4, 4\times 8, 4\times 16$, $D\in\{3..8\}$)

Fitting $\delta(L,D) = C L^{a_L} D^{-b_D}$ yields **positive** $a_L$ even at fixed width $L_x=4$:
- `PEPS-SU`: $a_L = +0.113 \pm 0.024$, $b_D = 1.065 \pm 0.041$ ($R^2_{\log} = 0.983$).
- `PEPS-DMRG`: $a_L = +0.213 \pm 0.047$, $b_D = 1.690 \pm 0.079$ ($R^2_{\log} = 0.975$); ratio $\delta(L=64)/\delta(L=16)$ grows from `1.000` ($D=3$) to `1.594` ($D=8$).
- **Optimization deficit:** $E_{\mathrm{SU}} - E_{\mathrm{DMRG}}$ is strictly positive at all 16 common $(L,D)$ pairs, spanning `0.0137` to `0.0323`/site — equal to **`14.7%–154.4%`** of the remaining DMRG error!

![2D Hubbard scaling models and SU vs DMRG optimization deficit](figures/fig1_hubbard_scaling.png)

## Primary-Source Dynamic PDF Audit

**Script:** `scripts/audit_literature.py` · **Output:** `data/audit_report.json`

Splits strictly into **13 `checked_by_calculation` entries** (`8` dynamically flagged, `5` consistent, **zero** hardcoded status booleans — verified by AST test `T32`) and **19 `manual_reading_only` entries**. Key flags: `AUD-01` (`4×16` power-law $\chi^2/\mathrm{dof}=160.73$, $\beta(D=6..14)=1.383$), `AUD-02` (factor-$L$ mismatch between Chan `2407.11235` $O(LD^6)$ and Lee+ `2208.02199` S6.2 $O(L^2D^6)$), `AUD-03` (`J_1`-`J_2` $D=10$ self-reference), `AUD-06` (missing 3D $\ln(2\Lambda\xi)$ factor in `2405.01489` Eqs. (2)–(3)), `AUD-08` (`2610.30321v3` `fPEPS` extrapolation `-0.7602(14)` vs `NN-GPEPS` `-0.7622(7)`), `AUD-10` (determinant Table S3 fit $N^{2.42}$ vs asymptotic $N^3$), `AUD-11` (`SU` deficit `14.7%–154.4%` of DMRG error), and `AUD-12` (`4×16` MPS-DMRG $D=9000$ gap `0.000246` vs reported extrap error `0.00005`).

## Independent C++17 Cross-Check & Adversarial Tamper Suite

`cpp/crosscheck.cpp` builds with zero warnings under `g++ -std=c++17 -O2 -Wall -Wextra -Werror` and cross-checks Theorems 1–5 independently (`T1_d2_rel = 6.35e-16`, `T2` exact Ising `Z`, `T3` 100k restart MC `-2.5083` + 10k Temple/quadratic/Weinstein fuzz checks with `0` violations plus explicit verification of the $\sqrt{0.1}|0\rangle+\sqrt{0.9}|1\rangle$ upper-branch counterexample, `T4` `2×2×2` & `2×2×4` Lanczos + `2×4` Hubbard Lanczos, `T5` Sherman–Morrison GLS `chi2 = 41927.176934`). `scripts/test_tamper.py` verifies `40/40` adversarial fault injections (including revision-1 regression tests `T37`–`T39` and revision-2 2-cone LSW test `T40`), `-O`/`PYTHONOPTIMIZE=1` exit-`2` refusals, static AST hygiene, and `manifest.json` SHA-256 verification.
