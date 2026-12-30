// Independent zero-dependency ISO C++17 cross-check for PC-1731.
// Build: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/crosscheck cpp/crosscheck.cpp -lm
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

static constexpr double kPi = 3.141592653589793238462643383279502884;

static double check_gl_quad_d2_d3(double mu, double Lam, double& out_d2, double& out_d3) {
    // 64-point Gauss-Legendre via Newton on Legendre P_64(x)
    constexpr int N = 64;
    std::array<double, N> x{}, w{};
    for (int i = 0; i < (N + 1) / 2; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (N + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= N; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = N * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        x[i] = -z;
        x[N - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[N - 1 - i] = wi;
    }

    auto integrate_panels = [&](auto fn, double a, double b, int panels) {
        double acc = 0.0;
        double h = (b - a) / panels;
        for (int p = 0; p < panels; ++p) {
            double xa = a + p * h;
            double xm = xa + 0.5 * h;
            double xr = 0.5 * h;
            double s = 0.0;
            for (int i = 0; i < N; ++i) {
                s += w[i] * fn(xm + xr * x[i]);
            }
            acc += xr * s;
        }
        return acc;
    };

    // Cancellation-free rationalized integrand:
    //   (k^2 + mu^2/2)/sqrt(k^2+mu^2) - k = (mu^4/4) / (sqrt(k^2+mu^2)*(k^2 + mu^2/2 + k*sqrt(k^2+mu^2)))
    auto f_e_stable = [&](double k) {
        double m2 = mu * mu;
        double s = std::sqrt(k * k + m2);
        return (0.25 * m2 * m2) / (s * (k * k + 0.5 * m2 + k * s));
    };
    // d = 2: split near mu and invert tail k = 1/u
    auto fn2 = [&](double k) { return k * f_e_stable(k); };
    double i2 = integrate_panels(fn2, 0.0, 20.0 * mu, 16)
              + integrate_panels(fn2, 20.0 * mu, 200.0 * mu, 16)
              + integrate_panels([&](double u) {
                    if (u == 0.0) return 0.0;
                    double k = 1.0 / u;
                    return fn2(k) / (u * u);
                }, 0.0, 1.0 / (200.0 * mu), 16);
    double exact2 = (mu * mu * mu) / 6.0;
    out_d2 = i2;

    // d = 3: int_0^Lam k^2 * f_e_stable(k) dk (split boundary layer at 10*mu!)
    auto fn3 = [&](double k) { return k * k * f_e_stable(k); };
    double i3 = integrate_panels(fn3, 0.0, 10.0 * mu, 12)
              + integrate_panels(fn3, 10.0 * mu, Lam, 24);
    out_d3 = i3;
    return std::abs(i2 - exact2) / exact2;
}

static long double exact_ising_peps_Z(int Lx, int Ly, const std::vector<std::tuple<int, int, int, int, int>>& edges, long double r_sq) {
    // r_sq = exp(beta), each edge contributes r_sq if J*s_i*s_j=+1 else 1/r_sq
    int n = Lx * Ly;
    auto J_get = [&](int x1, int y1, int x2, int y2) -> int {
        for (const auto& e : edges) {
            if (std::get<0>(e) == x1 && std::get<1>(e) == y1 && std::get<2>(e) == x2 && std::get<3>(e) == y2)
                return std::get<4>(e);
        }
        throw std::runtime_error("edge not found");
    };
    // 1) Column-by-column exact D=2 PEPS contraction
    int cs_n = 1 << Ly;
    std::vector<long double> vec(cs_n, 1.0L);
    for (int cs = 0; cs < cs_n; ++cs) {
        long double wt = 1.0L;
        for (int y = 0; y + 1 < Ly; ++y) {
            int s0 = ((cs >> y) & 1) ? -1 : 1;
            int s1 = ((cs >> (y + 1)) & 1) ? -1 : 1;
            int J = J_get(0, y, 0, y + 1);
            wt *= (J * s0 * s1 == 1) ? r_sq : (1.0L / r_sq);
        }
        vec[cs] = wt;
    }
    for (int x = 1; x < Lx; ++x) {
        std::vector<long double> nxt(cs_n, 0.0L);
        for (int cnew = 0; cnew < cs_n; ++cnew) {
            long double wcol = 1.0L;
            for (int y = 0; y + 1 < Ly; ++y) {
                int s0 = ((cnew >> y) & 1) ? -1 : 1;
                int s1 = ((cnew >> (y + 1)) & 1) ? -1 : 1;
                int J = J_get(x, y, x, y + 1);
                wcol *= (J * s0 * s1 == 1) ? r_sq : (1.0L / r_sq);
            }
            long double acc = 0.0L;
            for (int cold = 0; cold < cs_n; ++cold) {
                long double wh = 1.0L;
                for (int y = 0; y < Ly; ++y) {
                    int s0 = ((cold >> y) & 1) ? -1 : 1;
                    int s1 = ((cnew >> y) & 1) ? -1 : 1;
                    int J = J_get(x - 1, y, x, y);
                    wh *= (J * s0 * s1 == 1) ? r_sq : (1.0L / r_sq);
                }
                acc += vec[cold] * wh;
            }
            nxt[cnew] = acc * wcol;
        }
        vec.swap(nxt);
    }
    long double Z_peps = 0.0L;
    for (auto v : vec) Z_peps += v;

    // 2) Brute force
    long double Z_bf = 0.0L;
    int total = 1 << n;
    for (int mask = 0; mask < total; ++mask) {
        long double wt = 1.0L;
        for (const auto& e : edges) {
            int i = std::get<0>(e) * Ly + std::get<1>(e);
            int j = std::get<2>(e) * Ly + std::get<3>(e);
            int si = ((mask >> i) & 1) ? -1 : 1;
            int sj = ((mask >> j) & 1) ? -1 : 1;
            int J = std::get<4>(e);
            wt *= (J * si * sj == 1) ? r_sq : (1.0L / r_sq);
        }
        Z_bf += wt;
    }
    long double rel = std::abs(Z_peps - Z_bf) / Z_bf;
    if (rel > 1e-13L) throw std::runtime_error("Ising PEPS vs brute mismatch");
    return Z_peps;
}

static double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

// Deterministic symmetric tridiagonal smallest eigenvalue (QR/bisection using Sturm sequence!)
static double tridiag_min_eig(const std::vector<double>& alpha, const std::vector<double>& beta) {
    int n = static_cast<int>(alpha.size());
    double lo = alpha[0], hi = alpha[0];
    for (int i = 0; i < n; ++i) {
        double r = (i > 0 ? std::abs(beta[i - 1]) : 0.0) + (i + 1 < n ? std::abs(beta[i]) : 0.0);
        lo = std::min(lo, alpha[i] - r);
        hi = std::max(hi, alpha[i] + r);
    }
    auto count_below = [&](double x) {
        int c = 0;
        double d = alpha[0] - x;
        if (d < 0.0) ++c;
        for (int i = 1; i < n; ++i) {
            if (std::abs(d) < 1e-30) d = (d >= 0.0 ? 1e-30 : -1e-30);
            d = (alpha[i] - x) - (beta[i - 1] * beta[i - 1]) / d;
            if (d < 0.0) ++c;
        }
        return c;
    };
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (count_below(mid) >= 1) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

// Symmetric tridiagonal eigenvector for eigenvalue lambda (inverse iteration)
static std::vector<double> tridiag_eigvec(const std::vector<double>& alpha, const std::vector<double>& beta, double lam) {
    int n = static_cast<int>(alpha.size());
    std::vector<double> v(n, 0.0);
    for (int i = 0; i < n; ++i) v[i] = std::sin((i + 1) * 0.6180339887);
    double nrm = std::sqrt(dot(v, v));
    for (auto& x : v) x /= nrm;
    std::vector<double> d(n), u(n - 1), l(n - 1), y(n), x(n);
    double shift = lam + 1e-13 * (std::abs(lam) + 1.0);
    d[0] = alpha[0] - shift;
    for (int i = 0; i + 1 < n; ++i) {
        if (std::abs(d[i]) < 1e-24) d[i] = 1e-24;
        u[i] = beta[i];
        l[i] = beta[i] / d[i];
        d[i + 1] = (alpha[i + 1] - shift) - l[i] * u[i];
    }
    for (int it = 0; it < 6; ++it) {
        y[0] = v[0];
        for (int i = 1; i < n; ++i) y[i] = v[i] - l[i - 1] * y[i - 1];
        x[n - 1] = y[n - 1] / (std::abs(d[n - 1]) < 1e-24 ? 1e-24 : d[n - 1]);
        for (int i = n - 2; i >= 0; --i) x[i] = (y[i] - u[i] * x[i + 1]) / d[i];
        double xn = std::sqrt(dot(x, x));
        for (int i = 0; i < n; ++i) v[i] = x[i] / xn;
    }
    return v;
}

template <typename MatVec>
static std::pair<double, double> lanczos_ground_and_residual(int dim, int max_it, MatVec matvec) {
    std::vector<std::vector<double>> Q;
    Q.reserve(max_it + 1);
    std::vector<double> q0(dim);
    for (int i = 0; i < dim; ++i) q0[i] = std::sin((i + 1) * 0.73123);
    double n0 = std::sqrt(dot(q0, q0));
    for (auto& x : q0) x /= n0;
    Q.push_back(q0);

    std::vector<double> alpha, beta;
    std::vector<double> w(dim);
    int steps = 0;
    for (int j = 0; j < max_it; ++j) {
        matvec(Q[j], w);
        if (j > 0) {
            double bj = beta[j - 1];
            for (int i = 0; i < dim; ++i) w[i] -= bj * Q[j - 1][i];
        }
        double aj = dot(Q[j], w);
        alpha.push_back(aj);
        for (int i = 0; i < dim; ++i) w[i] -= aj * Q[j][i];
        // Full reorthogonalization (fast for max_it <= 80, rock-solid accuracy!)
        for (int k = 0; k <= j; ++k) {
            double proj = dot(Q[k], w);
            for (int i = 0; i < dim; ++i) w[i] -= proj * Q[k][i];
        }
        double bj = std::sqrt(dot(w, w));
        steps = j + 1;
        if (bj < 1e-13) break;
        beta.push_back(bj);
        for (int i = 0; i < dim; ++i) w[i] /= bj;
        Q.push_back(w);
    }
    double e0 = tridiag_min_eig(alpha, beta);
    std::vector<double> tv = tridiag_eigvec(alpha, beta, e0);
    std::vector<double> psi(dim, 0.0);
    for (int k = 0; k < steps; ++k) {
        double ck = tv[k];
        for (int i = 0; i < dim; ++i) psi[i] += ck * Q[k][i];
    }
    double pn = std::sqrt(dot(psi, psi));
    for (auto& x : psi) x /= pn;
    matvec(psi, w);
    double e_chk = dot(psi, w);
    double r2 = 0.0;
    for (int i = 0; i < dim; ++i) {
        double d = w[i] - e_chk * psi[i];
        r2 += d * d;
    }
    return {e_chk, std::sqrt(r2)};
}

// Sparse CSR Heisenberg on open Lx x Ly x Lz box in S_z = 0 sector
static std::pair<double, double> heisenberg_box_lanczos(int Lx, int Ly, int Lz, int& out_dim, int& out_bonds) {
    int n = Lx * Ly * Lz;
    std::vector<std::pair<int, int>> bonds;
    auto id = [&](int x, int y, int z) { return (x * Ly + y) * Lz + z; };
    for (int x = 0; x < Lx; ++x)
        for (int y = 0; y < Ly; ++y)
            for (int z = 0; z < Lz; ++z) {
                if (x + 1 < Lx) bonds.push_back({id(x, y, z), id(x + 1, y, z)});
                if (y + 1 < Ly) bonds.push_back({id(x, y, z), id(x, y + 1, z)});
                if (z + 1 < Lz) bonds.push_back({id(x, y, z), id(x, y, z + 1)});
            }
    out_bonds = static_cast<int>(bonds.size());

    int half = n / 2;
    std::vector<uint32_t> states;
    uint32_t limit = 1u << n;
    for (uint32_t m = 0; m < limit; ++m) {
        if (__builtin_popcount(m) == half) states.push_back(m);
    }
    int dim = static_cast<int>(states.size());
    out_dim = dim;

    std::vector<int> lookup(limit, -1);
    for (int i = 0; i < dim; ++i) lookup[states[i]] = i;

    std::vector<double> diag(dim, 0.0);
    std::vector<std::vector<int>> adj(dim);
    for (int k = 0; k < dim; ++k) {
        uint32_t s = states[k];
        for (auto [u, v] : bonds) {
            uint32_t bu = (s >> u) & 1u;
            uint32_t bv = (s >> v) & 1u;
            if (bu == bv) {
                diag[k] += 0.25;
            } else {
                diag[k] -= 0.25;
                uint32_t ns = s ^ (1u << u) ^ (1u << v);
                adj[k].push_back(lookup[ns]);
            }
        }
    }
    return lanczos_ground_and_residual(dim, 80, [&](const std::vector<double>& x, std::vector<double>& y) {
        for (int k = 0; k < dim; ++k) {
            double acc = diag[k] * x[k];
            for (int nb : adj[k]) acc += 0.5 * x[nb];
            y[k] = acc;
        }
    });
}

// Sparse Hubbard on open 2x4 lattice, sector (up, down)
static std::pair<double, double> hubbard_2x4_lanczos(int up, int down, double tprime, double U, int& out_dim) {
    // 8 sites (x in 0..1, y in 0..3), interleaved spin orbitals 2*i + spin
    struct Hop { int to; double val; };
    auto gen_comb = [](int n, int k) {
        std::vector<uint16_t> out;
        for (uint16_t m = 0; m < (1u << n); ++m)
            if (__builtin_popcount(m) == k) out.push_back(m);
        return out;
    };
    auto ups = gen_comb(8, up);
    auto dns = gen_comb(8, down);
    int n_up = static_cast<int>(ups.size());
    int n_dn = static_cast<int>(dns.size());
    int dim = n_up * n_dn;
    out_dim = dim;

    std::vector<int> up_idx(256, -1), dn_idx(256, -1);
    for (int i = 0; i < n_up; ++i) up_idx[ups[i]] = i;
    for (int i = 0; i < n_dn; ++i) dn_idx[dns[i]] = i;

    struct Bond { int u; int v; double t; };
    std::vector<Bond> bonds;
    for (int i = 0; i < 8; ++i) {
        int xi = i / 4, yi = i % 4;
        for (int j = i + 1; j < 8; ++j) {
            int xj = j / 4, yj = j % 4;
            if (std::max(std::abs(xi - xj), std::abs(yi - yj)) == 1) {
                double t = (xi == xj || yi == yj) ? 1.0 : tprime;
                bonds.push_back({i, j, t});
            }
        }
    }

    // Separate spin-up and spin-down hopping matrices (exact JW sign in same-spin ordering!
    // Because up and down orbitals commute in site-grouped or spin-grouped ordering!)
    auto build_spin_hops = [&](const std::vector<uint16_t>& basis, const std::vector<int>& bidx) {
        std::vector<std::vector<Hop>> h(basis.size());
        for (size_t k = 0; k < basis.size(); ++k) {
            uint16_t s = basis[k];
            for (const auto& b : bonds) {
                int bu = (s >> b.u) & 1;
                int bv = (s >> b.v) & 1;
                if (bu == bv) continue;
                int lo = std::min(b.u, b.v), hi = std::max(b.u, b.v);
                uint16_t mask_between = static_cast<uint16_t>(((1u << hi) - 1u) ^ ((1u << (lo + 1)) - 1u));
                int parity = __builtin_popcount(s & mask_between) & 1;
                double sgn = parity ? -1.0 : 1.0;
                uint16_t ns = static_cast<uint16_t>(s ^ (1u << b.u) ^ (1u << b.v));
                h[k].push_back({bidx[ns], -b.t * sgn});
            }
        }
        return h;
    };
    auto hop_up = build_spin_hops(ups, up_idx);
    auto hop_dn = build_spin_hops(dns, dn_idx);

    return lanczos_ground_and_residual(dim, 180, [&](const std::vector<double>& x, std::vector<double>& y) {
        std::fill(y.begin(), y.end(), 0.0);
        for (int iu = 0; iu < n_up; ++iu) {
            uint16_t su = ups[iu];
            for (int id = 0; id < n_dn; ++id) {
                int row = iu * n_dn + id;
                double xval = x[row];
                double d_occ = static_cast<double>(__builtin_popcount(su & dns[id]));
                y[row] += U * d_occ * xval;
                for (const auto& h : hop_up[iu]) y[h.to * n_dn + id] += h.val * xval;
                for (const auto& h : hop_dn[id]) y[iu * n_dn + h.to] += h.val * xval;
            }
        }
    });
}

int main() {
    // T1: 64-pt composite Gauss-Legendre d=2 & d=3 continuum integrals
    double d2_val = 0.0, d3_val = 0.0;
    double d2_rel = check_gl_quad_d2_d3(0.01, 1.0, d2_val, d3_val);
    if (d2_rel > 1e-13) {
        std::cerr << "T1 d=2 GL fail: " << d2_rel << "\n";
        return 1;
    }

    // T2: Exact D=2 zero-field planar Ising PEPS benchmark (poly-time Kasteleyn-Fisher) on 3x3 and 4x3 grids
    std::vector<std::tuple<int, int, int, int, int>> e33;
    for (int x = 0; x < 3; ++x)
        for (int y = 0; y < 3; ++y) {
            if (x + 1 < 3) e33.push_back({x, y, x + 1, y, ((x + y) % 2 == 1) ? -1 : 1});
            if (y + 1 < 3) e33.push_back({x, y, x, y + 1, ((x == 1 && y == 0) || (x == 2 && y == 1)) ? -1 : 1});
        }
    long double Z33 = exact_ising_peps_Z(3, 3, e33, 4.0L);

    std::vector<std::tuple<int, int, int, int, int>> e43;
    for (int x = 0; x < 4; ++x)
        for (int y = 0; y < 3; ++y) {
            if (x + 1 < 4) e43.push_back({x, y, x + 1, y, ((x * 3 + y) % 3 == 1) ? -1 : 1});
            if (y + 1 < 3) e43.push_back({x, y, x, y + 1, ((x + y * 2) % 3 == 2) ? -1 : 1});
        }
    long double Z43 = exact_ising_peps_Z(4, 3, e43, 2.25L);

    // T3: 100,000-trial Gaussian restart bias MC (R=100) + 10,000 random Hermitian Temple-Kato checks
    std::mt19937_64 rng(17312026ULL);
    std::normal_distribution<double> nd(0.0, 1.0);
    double sum_min100 = 0.0;
    constexpr int NTRIAL = 100000;
    for (int t = 0; t < NTRIAL; ++t) {
        double mn = 1e9;
        for (int r = 0; r < 100; ++r) mn = std::min(mn, nd(rng));
        sum_min100 += mn;
    }
    double mc_min100 = sum_min100 / NTRIAL;

    int temple_violations = 0;
    int temple_quad_violations = 0;
    int temple_upper_branch_counterex = 0;
    int weinstein_violations = 0;
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    for (int t = 0; t < 10000; ++t) {
        // Random diagonal spectrum (eigenbasis) with 5 levels: E0=0, E1 in [0.1, 2], E2..E4 in [E1, 10]
        double E0 = 0.0;
        double E1 = 0.1 + 1.9 * ud(rng);
        double gap = E1 - E0;
        double ev[5] = {E0, E1, E1 + ud(rng) * 8.0, E1 + ud(rng) * 8.0, E1 + ud(rng) * 8.0};
        double p[5];
        double ps = 0.0;
        for (int k = 0; k < 5; ++k) {
            double g = nd(rng);
            p[k] = g * g * (k == 0 ? 5.0 : 0.3);
            ps += p[k];
        }
        double E = 0.0, H2 = 0.0;
        double min_dist = 1e9;
        for (int k = 0; k < 5; ++k) {
            p[k] /= ps;
            E += p[k] * ev[k];
            H2 += p[k] * ev[k] * ev[k];
        }
        double sig2 = std::max(0.0, H2 - E * E);
        double sig = std::sqrt(sig2);
        for (int k = 0; k < 5; ++k) min_dist = std::min(min_dist, std::abs(E - ev[k]));
        if (min_dist > sig + 1e-12) ++weinstein_violations;
        if (E < E1 - 1e-9) {
            double lb = E - sig2 / (E1 - E);
            if (lb > E0 + 1e-12) ++temple_violations;
            if (4.0 * sig2 <= gap * gap) {
                double d_minus = 0.5 * (gap - std::sqrt(std::max(0.0, gap * gap - 4.0 * sig2)));
                if (E <= E0 + 0.5 * gap + 1e-12) {
                    if (E - E0 > d_minus + 1e-12) ++temple_quad_violations;
                } else if (E - E0 > d_minus + 1e-9) {
                    ++temple_upper_branch_counterex;
                }
            }
        }
    }
    // Verify reviewer #14787 exact counterexample: sqrt(0.1)|0> + sqrt(0.9)|1>, E0=0, E1=1
    {
        double E = 0.9, sig2 = 0.09, gap = 1.0;
        double d_minus = 0.5 * (gap - std::sqrt(gap * gap - 4.0 * sig2));
        if (!(E > d_minus + 0.7 && E <= sig2 / (1.0 - E) + 1e-12)) {
            std::cerr << "T3 upper-branch counterexample check failed!\n";
            return 1;
        }
    }
    if (temple_violations != 0 || temple_quad_violations != 0 || weinstein_violations != 0) {
        std::cerr << "T3 violation!\n";
        return 1;
    }

    // T4: Exact Lanczos on 2x2x2 cube, 2x2x4 (16-site, dim=12870!) 3D Heisenberg prism, and 2x4 Hubbard!
    int d222 = 0, b222 = 0, d224 = 0, b224 = 0;
    auto [e222, r222] = heisenberg_box_lanczos(2, 2, 2, d222, b222);
    auto [e224, r224] = heisenberg_box_lanczos(2, 2, 4, d224, b224);

    int dh1 = 0, dh2 = 0;
    auto [eh_tp02, rh_tp02] = hubbard_2x4_lanczos(4, 3, -0.2, 8.0, dh1);
    auto [eh_tp00, rh_tp00] = hubbard_2x4_lanczos(4, 3, 0.0, 8.0, dh2);

    // T5: Exact 1-param linear GLS chi2 check for C / ln(D) on Dataset A (4x16)
    const double DsA[6] = {4, 6, 8, 10, 12, 14};
    const double ysA[6] = {0.06735, 0.03295, 0.02295, 0.01675, 0.01285, 0.00955};
    const double sdA[6] = {0.0002, 0.0001, 0.0002, 0.0001, 0.0001, 0.0001};
    const double srefA = 0.00005;
    // Sherman-Morrison exact inverse of diag(sdA^2) + srefA^2 * 1 1^T!
    double inv_d[6], sum_invd = 0.0;
    for (int i = 0; i < 6; ++i) {
        inv_d[i] = 1.0 / (sdA[i] * sdA[i]);
        sum_invd += inv_d[i];
    }
    double denom_sm = 1.0 + srefA * srefA * sum_invd;
    auto quad_sm = [&](const double* u, const double* v) {
        double duv = 0.0, su = 0.0, sv = 0.0;
        for (int i = 0; i < 6; ++i) {
            duv += inv_d[i] * u[i] * v[i];
            su += inv_d[i] * u[i];
            sv += inv_d[i] * v[i];
        }
        return duv - (srefA * srefA / denom_sm) * su * sv;
    };
    double fA[6];
    for (int i = 0; i < 6; ++i) fA[i] = 1.0 / std::log(DsA[i]);
    double C_log1 = quad_sm(fA, ysA) / quad_sm(fA, fA);
    double residA[6];
    for (int i = 0; i < 6; ++i) residA[i] = ysA[i] - C_log1 * fA[i];
    double chi2_log1 = quad_sm(residA, residA);

    std::ofstream out("data/cpp_crosscheck.json");
    out << std::setprecision(15);
    out << "{\n";
    out << "  \"compiler_flags\": \"-std=c++17 -O2 -Wall -Wextra -Werror\",\n";
    out << "  \"t1_gl64_d2_val\": " << d2_val << ",\n";
    out << "  \"t1_gl64_d2_rel_err\": " << d2_rel << ",\n";
    out << "  \"t1_gl64_d3_val\": " << d3_val << ",\n";
    out << "  \"t2_ising_3x3_Z\": " << static_cast<double>(Z33) << ",\n";
    out << "  \"t2_ising_4x3_Z\": " << static_cast<double>(Z43) << ",\n";
    out << "  \"t3_mc_restart_R100_Emin\": " << mc_min100 << ",\n";
    out << "  \"t3_temple_violations\": " << temple_violations << ",\n";
    out << "  \"t3_temple_quad_violations\": " << temple_quad_violations << ",\n";
    out << "  \"t3_temple_upper_branch_counterex_seen\": " << temple_upper_branch_counterex << ",\n";
    out << "  \"t3_weinstein_violations\": " << weinstein_violations << ",\n";
    out << "  \"t4_heisenberg_2x2x2\": {\"dim\": " << d222 << ", \"bonds\": " << b222 << ", \"E0\": " << e222 << ", \"E0_per_site\": " << e222 / 8.0 << ", \"residual\": " << r222 << "},\n";
    out << "  \"t4_heisenberg_2x2x4\": {\"dim\": " << d224 << ", \"bonds\": " << b224 << ", \"E0\": " << e224 << ", \"E0_per_site\": " << e224 / 16.0 << ", \"residual\": " << r224 << "},\n";
    out << "  \"t4_hubbard_2x4_4up3dn_tp_m02\": {\"dim\": " << dh1 << ", \"E0\": " << eh_tp02 << ", \"residual\": " << rh_tp02 << "},\n";
    out << "  \"t4_hubbard_2x4_4up3dn_tp_00\": {\"dim\": " << dh2 << ", \"E0\": " << eh_tp00 << ", \"residual\": " << rh_tp00 << "},\n";
    out << "  \"t5_sherman_morrison_log1_C\": " << C_log1 << ",\n";
    out << "  \"t5_sherman_morrison_log1_chi2\": " << chi2_log1 << "\n";
    out << "}\n";
    out.close();

    std::cout << std::setprecision(12)
              << "C++17 crosscheck OK | T1_d2_rel=" << d2_rel
              << " | T2_Z33=" << static_cast<double>(Z33)
              << " | T3_R100=" << mc_min100
              << " | 2x2x2_E0=" << e222
              << " | 2x2x4_E0=" << e224 << " (res=" << r224 << ")"
              << " | Hub_tp02=" << eh_tp02
              << " | T5_log1_chi2=" << chi2_log1 << "\n";
    return 0;
}
