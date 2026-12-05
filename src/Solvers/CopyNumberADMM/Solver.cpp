#include "Solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>

#include <spdlog/spdlog.h>

#include "DiGraph.h"
#include "../L2/Solver.h"
#include "../../Polynomial.h"

namespace CopyNumberADMM {
namespace {
    const double INF = std::numeric_limits<double>::infinity();
    // exact pins: a component whose mass is below this is fixed (mass 0): a tiny positive mass only makes ADMM
    // chase frequencies of order 1e-11 that change the loss by less than the tolerance
    const double kMassFloor = 1e-9;

    // Compressed sparse rows.
    struct Sparse {
        int rows = 0, cols = 0;
        std::vector<int> ptr, idx;
        std::vector<double> val;

        void multiply(const std::vector<double>& x, std::vector<double>& y) const {
            y.assign(rows, 0.0);
            for (int r = 0; r < rows; ++r) {
                double s = 0.0;
                for (int p = ptr[r]; p < ptr[r + 1]; ++p) s += val[p] * x[idx[p]];
                y[r] = s;
            }
        }

        Sparse transpose() const {
            Sparse t;
            t.rows = cols;
            t.cols = rows;
            t.ptr.assign(cols + 1, 0);
            for (int c : idx) t.ptr[c + 1]++;
            for (int c = 0; c < cols; ++c) t.ptr[c + 1] += t.ptr[c];
            t.idx.resize(idx.size());
            t.val.resize(val.size());
            std::vector<int> next(t.ptr.begin(), t.ptr.end() - 1);
            for (int r = 0; r < rows; ++r) {
                for (int p = ptr[r]; p < ptr[r + 1]; ++p) {
                    int q = next[idx[p]]++;
                    t.idx[q] = r;
                    t.val[q] = val[p];
                }
            }
            return t;
        }
    };

    double xlogy(double x, double y) { return x == 0.0 ? 0.0 : x * std::log(y); }

    // Binomial negative log-likelihood of the VAF p, +inf outside [0, 1].
    double binomial_loss(double p, double v, double d) {
        if (p < 0.0 || p > 1.0) return INF;
        return -xlogy(v, p) - xlogy(d - v, 1.0 - p);
    }

    // argmin over p in [0, 1] of binomial_loss(p) + r/2 (p - w)^2, i.e. the
    // y-update (12) in the scaled variable p = y / hat c with r = rho hat c^2.
    // Safeguarded Newton steps on the derivative, which is increasing on (0, 1),
    // started from `start` if it lies in (0, 1) (the previous iterate) and
    // otherwise from a root of the cubic (16) by Cardano's formula.
    double binomial_prox(double r, double w, double v, double d, double start) {
        if (d == 0) return std::clamp(w, 0.0, 1.0);
        if (v == 0 && d - r * w >= 0.0) return 0.0;
        if (v == d && r * (1.0 - w) - d <= 0.0) return 1.0;

        // Warm start: Newton from `start` (the previous iterate), kept only while every step
        // stays inside the bracket that the sign of the derivative gives; otherwise Cardano.
        if (start > 0.0 && start < 1.0) {
            double p = start, lo = 0.0, hi = 1.0;
            for (int it = 0; it < 8; ++it) {
                double phi = r * (p - w) - v / p + (d - v) / (1.0 - p);
                if (phi > 0.0) hi = p; else lo = p;
                double dphi = r + v / (p * p) + (d - v) / ((1.0 - p) * (1.0 - p));
                double next = p - phi / dphi;
                if (std::abs(next - p) <= 1e-15 * std::max(1.0, p)) return std::clamp(next, lo, hi);
                if (!(next > lo && next < hi)) break;
                p = next;
            }
        }
        double p = 0.5;
        {
            double x1 = -1, x2 = -1, x3 = -1;
            if (v > 0 && v < d) {
                solve_cubic(-r, r * (1.0 + w), d - r * w, -v, x1, x2, x3);
            } else if (v == 0) {
                solve_quadratic(-r, r * (1.0 + w), d - r * w, x1, x2);
            } else {
                solve_quadratic(r, -r * w, -d, x1, x2);
            }
            for (double x : {x1, x2, x3}) {
                if (x > 0.0 && x < 1.0) { p = x; break; }
            }
        }

        double lo = 0.0, hi = 1.0;
        for (int it = 0; it < 100; ++it) {
            double phi = r * (p - w) - v / p + (d - v) / (1.0 - p);
            if (phi > 0.0) hi = p; else lo = p;
            double dphi = r + v / (p * p) + (d - v) / ((1.0 - p) * (1.0 - p));
            double next = p - phi / dphi;
            if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
            if (std::abs(next - p) <= 1e-15 * std::max(1.0, p)) { p = next; break; }
            p = next;
        }
        return p;
    }

// Fast path of the y-update for all SNVs at once: kNewtonSteps plain Newton steps on the
// derivative of binomial_loss(p) + r/2 (p - w)^2, from the previous value of each SNV. No
// branches, so the loop vectorizes. An SNV is marked done only if its start was in (0, 1), its
// result is in (0, 1) and its last step was at most 1e-8 p (1 - p), so that the error left after
// that step is negligible; every other SNV is redone by the safeguarded binomial_prox.
constexpr int kNewtonSteps = 3;

static void binomial_prox_fast(int n, const double* r, const double* w, const double* v, const double* dv,
                               const double* p0, double* p, unsigned char* done) {
#pragma clang loop vectorize(enable)
    for (int i = 0; i < n; ++i) {
        const bool started = p0[i] > 0.0 && p0[i] < 1.0;
        double x = started ? p0[i] : 0.5, step = 1.0;
        for (int it = 0; it < kNewtonSteps; ++it) {
            const double a = 1.0 / x, b = 1.0 / (1.0 - x);
            const double phi = r[i] * (x - w[i]) - v[i] * a + dv[i] * b;   // derivative
            const double dphi = r[i] + v[i] * a * a + dv[i] * b * b;      // second derivative
            step = phi / dphi;
            x -= step;
        }
        p[i] = x;
        done[i] = started && x > 0.0 && x < 1.0 && std::abs(step) <= 1e-8 * x * (1.0 - x);
    }
}

// The fast path of the y-update for the rows with the extended loss (binomial_prox_fast for the read-error loss), from the
// previous value of each row (NaN: none). Row i has rate e[i] and tangent point tp[i] (Instance::error_threshold). A
// row is done if it started, has a positive tangent point and its last step was at most 1e-8 of the smaller argument
// of phi (which is at least the tangent point); every other row is redone by err_prox.
static void err_prox_fast(int n, const double* r, const double* w, const double* v, const double* dv, const double* e,
                          const double* tp, const double* p0, double* p, unsigned char* done) {
    for (int i = 0; i < n; ++i) {
        const double ei = e[i], ti = tp[i], a = 1.0 - 2.0 * ei;
        const bool started = p0[i] == p0[i];
        double x = started ? p0[i] : w[i], step = 1.0, tmin = 0.0;
        for (int it = 0; it < kNewtonSteps; ++it) {
            const double t1 = ei + a * x, t2 = ei + a * (1.0 - x);
            const double s1 = std::max(t1, ti), s2 = std::max(t2, ti);
            const double phi = r[i] * (x - w[i]) - v[i] * a / s1 + dv[i] * a / s2;
            const double dphi = r[i] + (t1 > ti ? v[i] * a * a / (s1 * s1) : 0.0) + (t2 > ti ? dv[i] * a * a / (s2 * s2) : 0.0);
            step = phi / dphi;
            x -= step;
            tmin = std::min(s1, s2);
        }
        p[i] = x;
        done[i] = started && ti > 0.0 && std::abs(step) <= 1e-8 * tmin;
    }
}

    // The root in [0, c] of a x^2 + b x + cc = 0 (a != 0) that the caller knows to be the larger (`larger`) or the
    // smaller of the two real roots, each root computed without cancellation (Numerical Recipes 5.6).
    double quadratic_root(double a, double b, double cc, bool larger, double c) {
        double disc = std::sqrt(std::max(b * b - 4.0 * a * cc, 0.0));
        double q = -0.5 * (b + (b >= 0.0 ? disc : -disc));
        double r1 = q / a, r2 = q != 0.0 ? cc / q : 0.0;
        return std::clamp(larger ? std::max(r1, r2) : std::min(r1, r2), 0.0, c);
    }

    // h_i(beta) = min over y in [0, c] of L_i(y) - beta y, a term of the lower bound d(beta) (24).
    // The minimizer y is evaluated together with its distance z = c - y to the upper end, and the loss as
    // -v log(y / c) - (d - v) log(z / c): when y is within rounding of c (a large beta, or reference reads that are
    // a rounding residue of real-valued reads, d - v ~ 1e-14 d), computing 1 - y / c from y loses every digit and
    // can give log(0), a term +inf and a lower bound +inf that certifies any point. Each of y and z is taken from
    // its own quadratic, whose small root is accurate; the smaller of the two fixes the other.
    double h_snv(double beta, double c, double v, double d) {
        if (d == 0) return beta > 0.0 ? -beta * c : 0.0;  // y = c or 0, no loss
        if (v == 0) {                                      // L = -d log(1 - y / c)
            if (beta <= d / c) return 0.0;                 // y = 0
            const double z = d / beta;
            return -d * std::log(z / c) - beta * (c - z);
        }
        if (v == d) {                                      // L = -d log(y / c)
            if (beta >= -d / c) return -beta * c;          // y = c
            const double y = -d / beta;
            return -d * std::log(y / c) - beta * y;
        }
        double y, z;
        if (beta == 0.0) {
            y = v * c / d;
            z = (d - v) * c / d;
        } else {
            // stationary point: beta y^2 + (d - beta c) y - v c = 0, a single root in (0, c) (the larger root if
            // beta > 0, when the other is negative; the smaller if beta < 0, when the other is above c), and in
            // z = c - y: beta z^2 - (beta c + d) z + (d - v) c = 0, the roles of the two roots swapped
            y = quadratic_root(beta, d - beta * c, -v * c, beta > 0.0, c);
            z = quadratic_root(beta, -(beta * c + d), (d - v) * c, beta < 0.0, c);
            if (y <= z) z = c - y; else y = c - z;
        }
        return -v * std::log(y / c) - (d - v) * std::log(z / c) - beta * y;
    }

    // The read-error model (Instance::error_rate e, Instance::error_threshold tau > 0), in the scaled variable
    // p = y / hat c:
    //   L(p) = v phi(e + a p) + (d - v) phi(e + a (1 - p)),  a = 1 - 2 e,
    // phi(t) = -log t for t >= tau and its tangent at tau, -log tau - (t - tau) / tau, below. The two arguments sum to
    // 1 and at most one is below tau (tau < 1/2), so L is the binomial loss of the probability e + a p where both
    // arguments are at least tau (with tau = e: on [0, 1]) and linear in the term that left it outside; finite,
    // convex and C^1 on R, with |L'| <= d a / tau. e = 0 and tau > 0 continue the binomial loss of p itself.
    inline double nlog_ext(double t, double tau) { return t >= tau ? -std::log(t) : -std::log(tau) - (t - tau) / tau; }

    double err_loss(double p, double v, double d, double e, double tau) {
        const double a = 1.0 - 2.0 * e;
        double L = 0.0;
        if (v != 0.0) L += v * nlog_ext(e + a * p, tau);
        if (d - v != 0.0) L += (d - v) * nlog_ext(e + a * (1.0 - p), tau);
        return L;
    }

    // dL/dp
    inline double err_dloss(double p, double v, double d, double e, double tau) {
        const double a = 1.0 - 2.0 * e;
        return -v * a / std::max(e + a * p, tau) + (d - v) * a / std::max(e + a * (1.0 - p), tau);
    }

    // d^2L/dp^2 (the one-sided value at the kinks, where an argument equals tau and L is not twice differentiable)
    inline double err_d2loss(double p, double v, double d, double e, double tau) {
        const double a = 1.0 - 2.0 * e, t1 = e + a * p, t2 = e + a * (1.0 - p);
        return (t1 > tau ? v * a * a / (t1 * t1) : 0.0) + (t2 > tau ? (d - v) * a * a / (t2 * t2) : 0.0);
    }

    // argmin over p in R of L(p) + r/2 (p - w)^2 (the y-update of a row with tangent point tau > 0): safeguarded
    // Newton on the derivative, which is increasing; the root lies within d a / (tau r) of w. `start`: the previous
    // iterate, NaN if none.
    double err_prox(double r, double w, double v, double d, double e, double tau, double start) {
        if (d == 0) return w;
        const double G = d * (1.0 - 2.0 * e) / tau;
        double lo = w - G / r, hi = w + G / r;
        double p = std::clamp(start == start ? start : w, lo, hi);
        for (int it = 0; it < 200; ++it) {
            const double g = r * (p - w) + err_dloss(p, v, d, e, tau);
            if (g > 0.0) hi = p; else if (g < 0.0) lo = p; else return p;
            double next = p - g / (r + err_d2loss(p, v, d, e, tau));
            if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
            if (std::abs(next - p) <= 1e-15 * std::max(1.0, std::abs(p))) return next;
            p = next;
        }
        return p;
    }

    // h_i(beta) for a row with tangent point tau > 0: the minimum over y in [ylo, yhi] of L(y) - beta y. L is finite
    // on R, so the minimum is over an interval that holds every value E_i f takes on the feasible set (the smallest
    // and largest multiplicity of the row over the clones, or its range on the pinned polytope with exact pins).
    // L' is continuous and nondecreasing: the minimizer is an end of the interval or the stationary point, which
    // has a closed form in each of the three pieces of L (the argument e + a p below tau, both at least tau, the
    // argument e + a (1 - p) below tau).
    double h_snv_err(double beta, double c, double v, double d, double e, double tau, double ylo, double yhi) {
        const double plo = ylo / c, phi = std::max(yhi / c, plo), b = beta * c;
        auto val = [&](double p) { return err_loss(p, v, d, e, tau) - b * p; };
        if (err_dloss(plo, v, d, e, tau) - b >= 0.0) return val(plo);
        if (err_dloss(phi, v, d, e, tau) - b <= 0.0) return val(phi);
        const double a = 1.0 - 2.0 * e, dv = d - v;
        const double p0 = (tau - e) / a, p1 = (1.0 - tau - e) / a;  // the kinks: e + a p0 = tau, e + a (1 - p1) = tau
        double p;
        if (err_dloss(p0, v, d, e, tau) - b > 0.0) {         // p < p0: dv a / (e + a (1 - p)) = b + v a / tau
            p = 1.0 - (dv * a / (b + v * a / tau) - e) / a;
        } else if (err_dloss(p1, v, d, e, tau) - b < 0.0) {  // p > p1: v a / (e + a p) = dv a / tau - b
            p = (v * a / (dv * a / tau - b) - e) / a;
        } else {  // x = e + a p in [tau, 1 - tau]: -v a / x + dv a / (1 - x) = b, i.e. b x^2 + (a d - b) x - a v = 0
            double x;
            if (b == 0.0) x = v / d;
            else if (v == 0.0) x = 1.0 - a * dv / b;
            else if (dv == 0.0) x = -a * v / b;
            else {
                x = quadratic_root(b, a * d - b, -a * v, b > 0.0, 1.0);
                const double z = quadratic_root(b, -(b + a * d), a * dv, b < 0.0, 1.0);
                if (x > z) x = 1.0 - z;
            }
            p = (std::clamp(x, tau, 1.0 - tau) - e) / a;
        }
        return val(std::clamp(p, plo, phi));
    }

    // The beta-binomial loss (Instance::precision s, finite; with the read-error rate e and tangent point tau of the
    // row, both 0 by default). In the scaled variable p = y / hat c, with a = 1 - 2 e and the variant probability
    // t1 = e + a p, t2 = 1 - t1 = e + a (1 - p):
    //   L(p) = B_v(t1) + B_{d-v}(t2) + C,
    //   B_n(t) = -[lnGamma(s t + n) - lnGamma(s t)] + n log s = -n log t - E(s t, n),
    //   C = lnGamma(s + d) - lnGamma(s) - d log s = E(s, d),
    // with E(x, n) = lnGamma(x + n) - lnGamma(x) - n log x (-> 0 as x -> inf). B_v(t1) + B_{d-v}(t2) is
    // FuncBetaBinomLlh(s, v, d - v, t1) (PiecewiseLinear/Func.h) plus d log s, and L is minus the beta-binomial log
    // pmf of v given d with mean t1 and precision s, plus log binom(d, v): the binomial loss -v log t1 - (d - v) log t2
    // has the same constant, and L = that binomial loss + E(s, d) - E(s t1, v) - E(s t2, d - v), which tends to it as
    // s -> inf. With psi the digamma and psi' the trigamma function,
    //   B_n'(t) = -s [psi(s t + n) - psi(s t)] < 0,  B_n''(t) = s^2 [psi'(s t) - psi'(s t + n)] > 0
    // (psi' is decreasing), so each B_n is convex and decreasing, and
    //   L'(p) = a [B_v'(t1) - B_{d-v}'(t2)],  L''(p) = a^2 [B_v''(t1) + B_{d-v}''(t2)].
    // With tau > 0 each B_n is continued below tau by its tangent at tau (as -log in the read-error loss): L is finite,
    // convex and C^1 on R, B_n'' is 0 below tau, and L' lies in [a B_v'(tau), -a B_{d-v}'(tau)]. With tau = 0 (and
    // e = 0) the domain is p in [0, 1] as for the binomial loss (+inf outside, and at an end with reads on its side).
    // The differences E(x, n), psi(x + n) - psi(x) and psi'(x) - psi'(x + n) (n real, n >= 0) are computed from n
    // itself, not from the rounded x + n: by the recurrence Gamma(x + 1) = x Gamma(x) up to x >= 12, then by the
    // asymptotic series, whose leading term is a log1p of n / x and whose other terms are differences
    // x^-k - (x + n)^-k = n sum_{j=1..k} x^-j (x + n)^-(k+1-j) (bb_powdiff). Each is then accurate to a few rounding
    // errors relative to its own size, also for n far below one ulp of x. The value of L is a sum of such terms of
    // opposite signs (E(s, d) - E(s t1, v) - E(s t2, d - v) next to the binomial loss), so its absolute error is a few
    // rounding errors of the largest of them (about 1e-11 at d = 25000 and s = 0.3).
    constexpr double kBBAsym = 12.0;

    // T[k] = (x^-k - y^-k) / n = sum_{j=1..k} u^j w^(k+1-j) for y = x + n, u = 1/x, w = 1/y, k = 1..K (bb_powdiff:
    // the increment n enters exactly); T_1 = u w, T_{k+1} = w (T_k + u^(k+1))
    template <int K>
    inline void bb_powdiff(double x, double n, double (&T)[K + 1]) {
        const double u = 1.0 / x, w = 1.0 / (x + n);
        double up = u;
        T[1] = u * w;
        for (int k = 1; k < K; ++k) {
            up *= u;
            T[k + 1] = w * (T[k] + up);
        }
    }

    // E(x, n) = lnGamma(x + n) - lnGamma(x) - n log x, x > 0, n >= 0
    double lgamma_excess(double x, double n) {
        if (n == 0.0) return 0.0;
        double acc = 0.0;
        if (x < kBBAsym) {
            const double m = std::ceil(kBBAsym - x);
            acc = n * std::log1p(m / x);
            for (int j = 0; j < static_cast<int>(m); ++j) acc -= std::log1p(n / (x + j));
            x += m;
        }
        // Stirling: lnGamma(z) = (z - 1/2) log z - z + log(2 pi) / 2 + S(z),
        // S(z) = z^-1 / 12 - z^-3 / 360 + z^-5 / 1260 - z^-7 / 1680 + z^-9 / 1188
        double T[10];
        bb_powdiff<9>(x, n, T);
        const double dS = T[1] / 12.0 - T[3] / 360.0 + T[5] / 1260.0 - T[7] / 1680.0 + T[9] / 1188.0;  // (S(x) - S(x + n)) / n
        return acc + (x + n - 0.5) * std::log1p(n / x) - n - n * dS;
    }

    // psi(x + n) - psi(x), x > 0, n >= 0
    double digamma_diff(double x, double n) {
        if (n == 0.0) return 0.0;
        double acc = 0.0;
        if (x < kBBAsym) {
            const int m = static_cast<int>(std::ceil(kBBAsym - x));
            for (int j = 0; j < m; ++j) acc += n / ((x + j) * (x + n + j));
            x += m;
        }
        // psi(z) = log z - 1/(2 z) - R(z), R(z) = z^-2 / 12 - z^-4 / 120 + z^-6 / 252 - z^-8 / 240 + z^-10 / 132
        double T[11];
        bb_powdiff<10>(x, n, T);
        const double dR = T[2] / 12.0 - T[4] / 120.0 + T[6] / 252.0 - T[8] / 240.0 + T[10] / 132.0;  // (R(x) - R(x + n)) / n
        return acc + std::log1p(n / x) + n * (0.5 * T[1] + dR);
    }

    // psi'(x) - psi'(x + n), x > 0, n >= 0
    double trigamma_diff(double x, double n) {
        if (n == 0.0) return 0.0;
        double acc = 0.0;
        if (x < kBBAsym) {
            const int m = static_cast<int>(std::ceil(kBBAsym - x));
            for (int j = 0; j < m; ++j) {
                const double a = x + j, b = x + n + j;
                acc += n * (a + b) / (a * a * b * b);
            }
            x += m;
        }
        // psi'(z) = z^-1 + z^-2 / 2 + z^-3 / 6 - z^-5 / 30 + z^-7 / 42 - z^-9 / 30 + 5 z^-11 / 66
        double T[12];
        bb_powdiff<11>(x, n, T);
        return acc + n * (T[1] + 0.5 * T[2] + T[3] / 6.0 - T[5] / 30.0 + T[7] / 42.0 - T[9] / 30.0 + 5.0 * T[11] / 66.0);
    }

    // B_n(t), continued below tau > 0 by its tangent; tau = 0: +inf for t <= 0 (n > 0)
    double bb_term(double t, double n, double s, double tau) {
        if (n == 0.0) return 0.0;
        if (t >= tau && t > 0.0) return -n * std::log(t) - lgamma_excess(s * t, n);
        if (!(tau > 0.0)) return INF;
        return -n * std::log(tau) - lgamma_excess(s * tau, n) - s * digamma_diff(s * tau, n) * (t - tau);
    }

    // B_n'(t) (constant below tau > 0; -inf at t <= 0 with tau = 0)
    double bb_dterm(double t, double n, double s, double tau) {
        if (n == 0.0) return 0.0;
        const double x = std::max(t, tau);
        if (!(x > 0.0)) return -INF;
        return -s * digamma_diff(s * x, n);
    }

    // B_n''(t) (0 below tau; the one-sided value at the kink)
    double bb_d2term(double t, double n, double s, double tau) {
        if (n == 0.0 || !(t > tau) || !(t > 0.0)) return 0.0;
        return s * s * trigamma_diff(s * t, n);
    }

    double bb_loss(double p, double v, double d, double s, double e, double tau) {
        if (!(tau > 0.0) && (p < 0.0 || p > 1.0)) return INF;
        const double a = 1.0 - 2.0 * e;
        return bb_term(e + a * p, v, s, tau) + bb_term(e + a * (1.0 - p), d - v, s, tau) + lgamma_excess(s, d);
    }

    // dL/dp
    double bb_dloss(double p, double v, double d, double s, double e, double tau) {
        const double a = 1.0 - 2.0 * e;
        return a * (bb_dterm(e + a * p, v, s, tau) - bb_dterm(e + a * (1.0 - p), d - v, s, tau));
    }

    // d^2L/dp^2
    double bb_d2loss(double p, double v, double d, double s, double e, double tau) {
        const double a = 1.0 - 2.0 * e;
        return a * a * (bb_d2term(e + a * p, v, s, tau) + bb_d2term(e + a * (1.0 - p), d - v, s, tau));
    }

    // The root of a continuous nondecreasing g on [lo, hi], with g(lo) <= 0 <= g(hi) (an end may be where g is
    // infinite), as {x, lo, hi, g(x)}: [lo, hi] still holds a root, so for f convex with f' = g on [lo, hi]
    //   min f >= f(x) - |g(x)| (hi - lo)
    // (f(x*) >= f(x) + g(x) (x* - x)): a certified lower bound whatever the stopping point. gd(x) returns (g, g').
    // Safeguarded Newton: the sign of g shrinks the bracket at every iterate; a Newton step inside the bracket is
    // taken, also onto an end not evaluated yet (where the root of a row in its tangent piece lies), and any other
    // step (outside, or onto an evaluated end, which can cycle between two ends) is replaced by bisection, geometric
    // when the bracket spans more than a factor 4 above 0 (rel) and at hi / 16 while lo is 0 (rel), so that a root
    // near a singular end at 0 is reached in a number of steps logarithmic in its size. Starts from `start`, else from `guess`, if inside the
    // bracket. Stops when a step or the bracket is at most tol = rtol |x| (rel: x is measured from a singular end)
    // or rtol max(1, |x|); with `certify` it then probes x a few tolerances on the side of the root to close the
    // bracket around it (the y-update needs no certificate). At most 300 iterations.
    struct BBRoot { double x, lo, hi, g; };
    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
    template <class GD>
    BBRoot bb_solve(const GD& gd, double lo, double hi, double start, double guess, bool rel, double rtol, bool certify) {
        auto bisect = [&]() {
            if (rel && lo == 0.0) return hi / 16.0;
            if (rel && lo > 0.0 && hi > 4.0 * lo) return std::sqrt(lo) * std::sqrt(hi);
            return 0.5 * (lo + hi);
        };
        double x = start > lo && start < hi ? start : guess > lo && guess < hi ? guess : bisect();
        double g = 0.0, step = 0.0;
        bool lo_seen = false, hi_seen = false;  // an end that is an evaluated iterate
        // x becomes an end of the bracket at every evaluation, so the bound above holds at every exit
        for (int it = 0;; ++it) {
            const auto [gx, dg] = gd(x);
            g = gx;
            if (g > 0.0) { hi = x; hi_seen = true; } else if (g < 0.0) { lo = x; lo_seen = true; } else return {x, x, x, 0.0};
            if (it == 300) break;
            double next = x - g / dg;
            if (!((next > lo && next < hi) || (next == lo && !lo_seen) || (next == hi && !hi_seen))) next = bisect();
            const double tol = rtol * (rel ? std::abs(x) : std::max(1.0, std::abs(x)));
            step = next - x;
            if (std::abs(step) <= tol || hi - lo <= tol) break;
            x = next;
        }
        // close the bracket: probe a few tolerances beyond x on the side of the root (a probe that does not cross
        // the root becomes the new x)
        if (!certify) return {x, lo, hi, g};
        const double tol = rtol * (rel ? std::abs(x) : std::max(1.0, std::abs(x)));
        for (double m : {4.0, 64.0}) {
            if (hi - lo <= 8.0 * tol) break;
            const double q = g > 0.0 ? x - m * std::max(std::abs(step), tol) : x + m * std::max(std::abs(step), tol);
            if (!(q > lo && q < hi)) break;
            const double gq = gd(q).first;
            if (gq > 0.0) hi = q; else if (gq < 0.0) lo = q; else return {q, q, q, 0.0};
            if ((gq > 0.0) != (g > 0.0)) break;
            x = q;
            g = gq;
        }
        return {x, lo, hi, g};
    }

    // (psi(x + n) - psi(x), psi'(x) - psi'(x + n)) together (the recurrence and the powers shared)
    std::pair<double, double> digamma_trigamma_diff(double x, double n) {
        if (n == 0.0) return {0.0, 0.0};
        double acc1 = 0.0, acc2 = 0.0;
        if (x < kBBAsym) {
            const int m = static_cast<int>(std::ceil(kBBAsym - x));
            for (int j = 0; j < m; ++j) {
                const double a = x + j, b = x + n + j, q = n / (a * b);
                acc1 += q;
                acc2 += q * (a + b) / (a * b);
            }
            x += m;
        }
        double T[12];
        bb_powdiff<11>(x, n, T);
        const double dR = T[2] / 12.0 - T[4] / 120.0 + T[6] / 252.0 - T[8] / 240.0 + T[10] / 132.0;
        return {acc1 + std::log1p(n / x) + n * (0.5 * T[1] + dR),
                acc2 + n * (T[1] + 0.5 * T[2] + T[3] / 6.0 - T[5] / 30.0 + T[7] / 42.0 - T[9] / 30.0 + 5.0 * T[11] / 66.0)};
    }

    // (B_n'(t), B_n''(t)) together, as bb_dterm and bb_d2term
    std::pair<double, double> bb_dterms(double t, double n, double s, double tau) {
        if (n == 0.0) return {0.0, 0.0};
        const double x = std::max(t, tau);
        if (!(x > 0.0)) return {-INF, 0.0};
        const auto [psi1, psi2] = digamma_trigamma_diff(s * x, n);
        return {-s * psi1, t > tau ? s * s * psi2 : 0.0};
    }

    // B_v'(t1) - B_{d-v}'(t2) and B_v''(t1) + B_{d-v}''(t2) at t1 = e + a p, t2 = e + a (1 - p)
    std::pair<double, double> bb_pair_derivs(double t1, double t2, double v, double d, double s, double tau) {
        const auto [g1, h1] = bb_dterms(t1, v, s, tau);
        const auto [g2, h2] = bb_dterms(t2, d - v, s, tau);
        return {g1 - g2, h1 + h2};
    }

    // argmin over p of L(p) + r/2 (p - w)^2, the y-update of a beta-binomial row. tau > 0: over R, where the root of
    // the derivative lies in [w + a B_{d-v}'(tau) / r, w - a B_v'(tau) / r]; tau = 0: over [0, 1], with the ends as
    // binomial_prox treats them. `start`: the previous iterate (ignored unless inside the bracket).
    double bb_prox(double r, double w, double v, double d, double s, double e, double tau, double start) {
        const double a = 1.0 - 2.0 * e;
        auto gd = [&](double p) {
            const auto [g1, g2] = bb_pair_derivs(e + a * p, e + a * (1.0 - p), v, d, s, tau);
            return std::make_pair(r * (p - w) + a * g1, r + a * a * g2);
        };
        if (tau > 0.0) {
            if (d == 0) return w;
            const double lo = w + a * bb_dterm(tau, d - v, s, tau) / r, hi = w - a * bb_dterm(tau, v, s, tau) / r;
            if (!(hi > lo)) return lo;
            return bb_solve(gd, lo, hi, start, w, false, 1e-14, false).x;
        }
        if (d == 0) return std::clamp(w, 0.0, 1.0);
        if (v == 0 && -r * w + bb_dloss(0.0, v, d, s, e, tau) >= 0.0) return 0.0;
        if (v == d && r * (1.0 - w) + bb_dloss(1.0, v, d, s, e, tau) <= 0.0) return 1.0;
        return bb_solve(gd, 0.0, 1.0, start, w, false, 1e-14, false).x;
    }

    // h_i(beta) of a beta-binomial row: the minimum of L(y) - beta y over y in [ylo, yhi] (tau > 0, the range of E_i f
    // on the feasible set, as in h_snv_err) or over [0, hat c] (tau = 0, as in h_snv). With b = beta hat c,
    // f(p) = L(p) - b p is convex and f' = L' - b is continuous and nondecreasing: the minimizer is an end of the
    // interval or the root of f' (no closed form), and the value returned is the certified lower bound of bb_solve,
    // f(p) - |f'(p)| (hi - lo), so that d(beta) stays a lower bound whatever the accuracy of the root. With tau = 0 a
    // root in (0, 1/2) is solved in p and one in [1/2, 1) in q = 1 - p, with t2 = q exactly (as h_snv computes z = c - y
    // from its own equation), so that both singular ends are resolved in relative terms.
    double h_snv_bb(double beta, double c, double v, double d, double s, double e, double tau, double ylo, double yhi) {
        const double b = beta * c;
        if (tau > 0.0) {
            const double plo = ylo / c, phi = std::max(yhi / c, plo), a = 1.0 - 2.0 * e;
            auto val = [&](double p) { return bb_loss(p, v, d, s, e, tau) - b * p; };
            if (bb_dloss(plo, v, d, s, e, tau) - b >= 0.0) return val(plo);
            if (bb_dloss(phi, v, d, s, e, tau) - b <= 0.0) return val(phi);
            auto gd = [&](double p) {
                const auto [g1, g2] = bb_pair_derivs(e + a * p, e + a * (1.0 - p), v, d, s, tau);
                return std::make_pair(a * g1 - b, a * a * g2);
            };
            const BBRoot r = bb_solve(gd, plo, phi, kNaN, kNaN, false, 1e-15, true);
            return val(r.x) - std::abs(r.g) * (r.hi - r.lo);
        }
        // tau = 0 (and e = 0): L = B_v(t1) + B_{d-v}(t2) + E(s, d) with t1 = p, t2 = 1 - p
        const double C = lgamma_excess(s, d);
        auto pair_loss = [&](double t1, double t2) { return bb_term(t1, v, s, 0.0) + bb_term(t2, d - v, s, 0.0) + C; };
        if (bb_dloss(0.0, v, d, s, 0.0, 0.0) - b >= 0.0) return pair_loss(0.0, 1.0);
        if (bb_dloss(1.0, v, d, s, 0.0, 0.0) - b <= 0.0) return pair_loss(1.0, 0.0) - b;
        const double gmid = bb_dloss(0.5, v, d, s, 0.0, 0.0) - b;
        if (gmid == 0.0) return pair_loss(0.5, 0.5) - 0.5 * b;
        if (gmid > 0.0) {  // root in (0, 1/2): in p, f(p) = L - b p
            auto gd = [&](double p) {
                const auto [g1, g2] = bb_pair_derivs(p, 1.0 - p, v, d, s, 0.0);
                return std::make_pair(g1 - b, g2);
            };
            const BBRoot r = bb_solve(gd, 0.0, 0.5, kNaN, kNaN, true, 1e-15, true);
            return pair_loss(r.x, 1.0 - r.x) - b * r.x - std::abs(r.g) * (r.hi - r.lo);
        }
        // root in [1/2, 1): in q = 1 - p, f = L - b + b q, df/dq = -(L' - b)
        auto gd = [&](double q) {
            const auto [g1, g2] = bb_pair_derivs(1.0 - q, q, v, d, s, 0.0);
            return std::make_pair(b - g1, g2);
        };
        const BBRoot r = bb_solve(gd, 0.0, 0.5, kNaN, kNaN, true, 1e-15, true);
        return pair_loss(1.0 - r.x, r.x) - b + b * r.x - std::abs(r.g) * (r.hi - r.lo);
    }

    // Euclidean projection onto the probability simplex (Duchi et al. 2008).
    void project_simplex(std::vector<double>& w) {
        std::vector<double> s(w);
        std::sort(s.begin(), s.end(), std::greater<double>());
        double css = 0.0, tau = 0.0;
        for (size_t j = 0; j < s.size(); ++j) {
            css += s[j];
            double t = (css - 1.0) / static_cast<double>(j + 1);
            if (s[j] - t > 0.0) tau = t;
        }
        for (double& x : w) x = std::max(x - tau, 0.0);
    }
}

// kappa = 1 / sqrt(lambda_min lambda_max) of N = Sigma0^(-1/2) E^T H E Sigma0^(-1/2), the root
// excluded, with H = diag(curv) and Sigma0 the damping (19) for R = H. This is the penalty
// 1 / sqrt(lambda_min lambda_max) of A Q^(-1) A^T that Ghadimi et al. (2015) show to be optimal
// for ADMM on quadratic problems, with A = H^(1/2) E and Q = Sigma0, the metric of the
// linearized f-update. lambda_max by power iteration, lambda_min by inverse iteration.
static double predicted_kappa(const Sparse& E, const std::vector<double>& curv, const std::vector<double>& row_abs, int root) {
    const int k = E.cols;
    std::vector<int> idx;
    std::vector<int> pos(k, -1);
    for (int v = 0; v < k; ++v) if (v != root) { pos[v] = static_cast<int>(idx.size()); idx.push_back(v); }
    const int m = static_cast<int>(idx.size());
    if (m == 0) return 1.0;
    std::vector<double> N(static_cast<size_t>(m) * m, 0.0), sigma0(m, 0.0);
    for (int r = 0; r < E.rows; ++r) {
        for (int a = E.ptr[r]; a < E.ptr[r + 1]; ++a) {
            int i = pos[E.idx[a]];
            if (i < 0) continue;
            sigma0[i] += curv[r] * std::abs(E.val[a]) * row_abs[r];
            for (int b = E.ptr[r]; b < E.ptr[r + 1]; ++b) {
                int j = pos[E.idx[b]];
                if (j >= 0) N[static_cast<size_t>(i) * m + j] += curv[r] * E.val[a] * E.val[b];
            }
        }
    }
    for (int i = 0; i < m; ++i) {
        if (!(sigma0[i] > 0.0)) return 1.0;
        for (int j = 0; j < m; ++j) N[static_cast<size_t>(i) * m + j] /= std::sqrt(sigma0[i] * sigma0[j]);
    }
    auto normalize = [](std::vector<double>& x) {
        double s = 0.0;
        for (double v : x) s += v * v;
        s = std::sqrt(s);
        for (double& v : x) v /= s;
        return s;
    };
    std::vector<double> x(m, 1.0), y(m);
    normalize(x);
    double lmax = 0.0;
    for (int it = 0; it < 200; ++it) {
        for (int i = 0; i < m; ++i) {
            double s = 0.0;
            for (int j = 0; j < m; ++j) s += N[static_cast<size_t>(i) * m + j] * x[j];
            y[i] = s;
        }
        lmax = normalize(y);
        x.swap(y);
    }
    // Cholesky N = C C^T for inverse iteration
    std::vector<double> C(N);
    for (int j = 0; j < m; ++j) {
        double s = C[static_cast<size_t>(j) * m + j];
        for (int l = 0; l < j; ++l) s -= C[static_cast<size_t>(j) * m + l] * C[static_cast<size_t>(j) * m + l];
        if (!(s > 1e-14 * lmax)) return 1.0;  // (nearly) singular: no prediction
        double cjj = std::sqrt(s);
        C[static_cast<size_t>(j) * m + j] = cjj;
        for (int i = j + 1; i < m; ++i) {
            double t = C[static_cast<size_t>(i) * m + j];
            for (int l = 0; l < j; ++l) t -= C[static_cast<size_t>(i) * m + l] * C[static_cast<size_t>(j) * m + l];
            C[static_cast<size_t>(i) * m + j] = t / cjj;
        }
    }
    std::fill(x.begin(), x.end(), 1.0);
    normalize(x);
    double inv = 0.0;
    for (int it = 0; it < 200; ++it) {
        for (int i = 0; i < m; ++i) {  // C z = x
            double t = x[i];
            for (int l = 0; l < i; ++l) t -= C[static_cast<size_t>(i) * m + l] * y[l];
            y[i] = t / C[static_cast<size_t>(i) * m + i];
        }
        for (int i = m - 1; i >= 0; --i) {  // C^T w = z
            double t = y[i];
            for (int l = i + 1; l < m; ++l) t -= C[static_cast<size_t>(l) * m + i] * y[l];
            y[i] = t / C[static_cast<size_t>(i) * m + i];
        }
        inv = normalize(y);
        x.swap(y);
    }
    double lmin = 1.0 / inv;
    double kappa = 1.0 / std::sqrt(lmin * lmax);
    return std::isfinite(kappa) && kappa > 0.0 ? kappa : 1.0;
}

constexpr int kMaxAnderson = 32;

// Everything that depends only on the tree, the rows of E, the reads and the penalty weights.
struct PreparedSolver::Impl {
    int k = 0, n = 0, ell = 0, root = -1, rows = 0, pen_start = 0;
    std::vector<int> parent, preorder, seg_start;
    std::vector<double> variant, total;
    std::vector<double> clip_depth;  // per SNV row: the depth of the warm start's VAF clip, total / row_snvs
    Sparse E, ET;
    std::vector<double> mu;        // mu_{s,(a,b)} in row order, then the penalty targets
    std::vector<double> wrow;      // state rows, then penalty rows
    std::vector<double> chat, rho, sigma, sqrt_sigma, sqrt_rho;
    std::vector<double> prox_r, prox_v, prox_dv;
    std::vector<int> pen_row;      // per entry of node_penalty: its row in mu (relative to n), or -1 if dropped
    std::vector<double> init_targets;
    double kappa = 0.0;
    digraph<int> tree;
    std::vector<int> vertex_map;
    std::vector<std::vector<double>> target, weight;
    std::unique_ptr<L2Solver::BasicSolver<double>> tsddp;
    double setup_ms = 0.0;
    // exact pins (Options::exact_pins)
    bool exact = false;
    std::vector<int> pin_entry;    // per entry of node_penalty: its node if it pins one, else -1
    std::vector<int> head;         // per node: nearest ancestor-or-self that is pinned or the root
    struct Comp {
        int h = -1;
        std::vector<int> nodes;    // head first, then the free nodes, in preorder
        digraph<int> g;
        std::vector<int> vmap;
        std::vector<std::vector<double>> tgt, wt;
        std::unique_ptr<L2Solver::BasicSolver<double>> solver;
    };
    std::vector<Comp> comps;
    // per SNV row i, for each component c on which P_i is not identically 0: c and the min and max of P_i over
    // its nodes (P_i(x) = sum of e_iv over the ancestors-or-self v of x), in CSR form; independent of the pins'
    // values, so the run's pinned-interval check needs only the masses
    std::vector<int> pin_iv_ptr, pin_iv_comp;
    std::vector<double> pin_iv_lo, pin_iv_hi;
    // read-error model (Instance::error_rate, error_threshold): the rate and the tangent point of every SNV row, and
    // the smallest and largest multiplicity of every row over the clones (the range of E_i f on the sum-condition
    // polytope, E_i f = sum_x u_x m_i(x)); a row has the extended loss iff its tangent point is positive
    bool any_err = false;
    std::vector<double> er, et, row_mlo, row_mhi;
    // beta-binomial loss (Instance::precision): the precision s of every SNV row (+inf: the binomial or read-error
    // loss above); a row has the beta-binomial loss iff its precision is finite
    bool any_bb = false;
    std::vector<double> sp;
    // row weights (Instance::row_weight): rw[i], the weight of SNV row i (the responsibility it carries), empty if
    // every weight is 1. A binomial or read-error row has its reads scaled to rw v, rw d at the preparation
    // (rw L(y; v, d) = L(y; rw v, rw d)). A beta-binomial row of positive weight keeps v, d and carries rw[i]: its loss
    // and gradient are rw L, rw L', its y-update is that of L with r / rw and its lower-bound term is rw h_i(beta / rw).
    // A beta-binomial row of weight 0 gets the reads 0, 0 and rw[i] = 1: its loss is then 0 on its domain, as for a
    // binomial row of weight 0, whose scaled reads are 0, 0. No row is removed, and the domain does not depend on the
    // weight (0 <= y <= hat c with tangent point 0, all of R otherwise).
    bool any_rw = false;
    std::vector<double> rw;

    Impl(const Instance& in, const Options& opt);
    Result run(const std::vector<double>& pen_targets, const Options& opt);
};

PreparedSolver::Impl::Impl(const Instance& in, const Options& opt) {
    auto start = std::chrono::high_resolution_clock::now();
    k = static_cast<int>(in.parent.size());
    n = static_cast<int>(in.multiplicity.size());
    ell = static_cast<int>(in.states.size());
    parent = in.parent;
    variant = in.variant;
    total = in.total;
    if (!in.error_rate.empty() || !in.error_threshold.empty()) {
        const size_t nr = in.multiplicity.size();
        auto per_row = [&](const std::vector<double>& x, const char* name) {
            if (x.size() != 1 && x.size() != nr)
                throw std::invalid_argument(std::string(name) + " must have one entry or one per SNV row");
            for (double e : x)
                if (!(e >= 0.0 && e < 0.5)) throw std::invalid_argument(std::string(name) + " must be in [0, 1/2)");
            std::vector<double> out(nr);
            for (size_t i = 0; i < nr; ++i) out[i] = x[x.size() == 1 ? 0 : i];
            return out;
        };
        er = in.error_rate.empty() ? std::vector<double>(nr, 0.0) : per_row(in.error_rate, "error_rate");
        et = in.error_threshold.empty() ? er : per_row(in.error_threshold, "error_threshold");
        for (size_t i = 0; i < nr; ++i) {
            if (er[i] > 0.0 && !(et[i] > 0.0))
                throw std::invalid_argument("error_threshold must be positive on every row with a positive error_rate");
            any_err = any_err || et[i] > 0.0;
        }
        if (any_err) {
            row_mlo.resize(nr);
            row_mhi.resize(nr);
            for (size_t i = 0; i < nr; ++i) {
                const auto& m = in.multiplicity[i];
                row_mlo[i] = m.empty() ? 0.0 : *std::min_element(m.begin(), m.end());
                row_mhi[i] = m.empty() ? 0.0 : *std::max_element(m.begin(), m.end());
            }
        } else {
            er.clear();
            et.clear();
        }
    }
    if (!in.precision.empty()) {
        const size_t nr = in.multiplicity.size();
        if (in.precision.size() != 1 && in.precision.size() != nr)
            throw std::invalid_argument("precision must have one entry or one per SNV row");
        for (double s : in.precision)
            if (!(s > 0.0)) throw std::invalid_argument("precision must be positive (+inf: the binomial loss)");
        sp.resize(nr);
        for (size_t i = 0; i < nr; ++i) {
            sp[i] = in.precision[in.precision.size() == 1 ? 0 : i];
            if (sp[i] > kMaxPrecision) sp[i] = INF;  // the binomial loss (Instance::precision)
            any_bb = any_bb || std::isfinite(sp[i]);
        }
        if (!any_bb) sp.clear();
    }
    if (!in.row_weight.empty()) {
        const size_t nr = in.multiplicity.size();
        if (in.row_weight.size() != 1 && in.row_weight.size() != nr)
            throw std::invalid_argument("row_weight must have one entry or one per SNV row");
        rw.resize(nr);
        for (size_t i = 0; i < nr; ++i) {
            rw[i] = in.row_weight[in.row_weight.size() == 1 ? 0 : i];
            if (!(rw[i] >= 0.0) || !std::isfinite(rw[i])) throw std::invalid_argument("row_weight must be finite and nonnegative");
            any_rw = any_rw || rw[i] != 1.0;
        }
        if (!any_rw) rw.clear();
        for (size_t i = 0; i < rw.size(); ++i) {
            if (any_bb && std::isfinite(sp[i])) {  // beta-binomial: carries the weight; weight 0: no reads, loss 0
                if (rw[i] == 0.0) { variant[i] = total[i] = 0.0; rw[i] = 1.0; }
                continue;
            }
            variant[i] *= rw[i];
            total[i] *= rw[i];
        }
    }
    if (!in.row_snvs.empty() && static_cast<int>(in.row_snvs.size()) != n) throw std::invalid_argument("row_snvs must have one entry per SNV row");
    clip_depth = total;
    for (int i = 0; i < static_cast<int>(in.row_snvs.size()); ++i) {
        if (!(in.row_snvs[i] >= 1.0)) throw std::invalid_argument("row_snvs must be at least 1");
        clip_depth[i] = total[i] / in.row_snvs[i];
    }

    std::vector<std::vector<int>> children(k);
    for (int v = 0; v < k; ++v) {
        if (in.parent[v] < 0) root = v; else children[in.parent[v]].push_back(v);
    }
    if (root < 0) throw std::invalid_argument("no root");
    preorder.push_back(root);
    for (size_t j = 0; j < preorder.size(); ++j) {
        for (int w : children[preorder[j]]) preorder.push_back(w);
    }
    if (static_cast<int>(preorder.size()) != k) throw std::invalid_argument("parent does not define a tree");

    // Event matrix E (Definition 2): SNV rows, then one row per (s, (a, b)).
    E.cols = k;
    E.ptr.push_back(0);
    auto push_row = [&](const std::vector<double>& row) {
        for (int v = 0; v < k; ++v) {
            if (row[v] != 0.0) { E.idx.push_back(v); E.val.push_back(row[v]); }
        }
        E.ptr.push_back(static_cast<int>(E.idx.size()));
        E.rows++;
    };
    std::vector<double> row(k);
    for (int i = 0; i < n; ++i) {
        bool present = false;
        for (int v = 0; v < k; ++v) {
            int par = in.parent[v] < 0 ? 0 : in.multiplicity[i][in.parent[v]];
            row[v] = in.multiplicity[i][v] - par;
            present = present || in.multiplicity[i][v] != 0;
        }
        // An SNV with multiplicity 0 in every clone has VAF 0, so variant reads make the loss infinite
        // (Definition 1(ii) excludes it); fail instead of iterating on an infeasible instance. (The reads after the row
        // weight: a row of weight 0 has none.)
        if (!present && variant[i] > 0.0)
            throw std::invalid_argument("SNV row " + std::to_string(i) + " has multiplicity 0 in every clone but " +
                                        std::to_string(in.variant[i]) + " variant reads");
        push_row(row);
    }
    seg_start.assign(ell + 1, n);
    std::vector<double> pen_w;
    std::vector<double> chat_seg(ell, 0.0);
    for (int s = 0; s < ell; ++s) {
        std::map<State, double> calls;
        if (s < static_cast<int>(in.state_fractions.size())) {
            for (auto& [a, b, m] : in.state_fractions[s]) calls[{a, b}] += m;
        }
        std::map<State, int> Cs;                  // C_s, in sorted order
        for (const State& st : in.states[s]) Cs[st] = 0;
        for (auto& [st, unused] : Cs) {
            for (int v = 0; v < k; ++v) {
                double chi = in.states[s][v] == st ? 1.0 : 0.0;
                double par = in.parent[v] < 0 ? 0.0 : (in.states[s][in.parent[v]] == st ? 1.0 : 0.0);
                row[v] = chi - par;
            }
            push_row(row);
            double m = calls.count(st) ? calls[st] : 0.0;
            mu.push_back(m);
            chat_seg[s] += (st.first + st.second) * m;
        }
        seg_start[s + 1] = E.rows;
    }
    // Node-frequency penalty rows: the row e_v of E (f_v), loss w (f_v - t)^2, no constraint set
    // (an unconstrained g in the y-update). Rows with w = 0 carry no loss and are dropped.
    pen_start = E.rows;
    exact = opt.exact_pins;
    for (auto& [v, t, w] : in.node_penalty) {
        pen_row.push_back(-1);
        if (v < 0 || v >= k) throw std::invalid_argument("node_penalty: node out of range");
        if (!(w >= 0.0) || !std::isfinite(w) || !std::isfinite(t)) throw std::invalid_argument("node_penalty: weight must be finite and nonnegative, target finite");
        init_targets.push_back(t);
        pin_entry.push_back(exact && w > 0.0 && v != root ? v : -1);
        if (exact) continue;
        if (w == 0.0) continue;
        pen_row.back() = static_cast<int>(mu.size());
        std::fill(row.begin(), row.end(), 0.0);
        row[v] = 1.0;
        push_row(row);
        mu.push_back(t);
        pen_w.push_back(w);
    }
    // Squared-loss rows on arbitrary rows of E (Instance::quad_rows), after the node-penalty rows: the row
    // m(v) - m(parent(v)), loss w (y - t)^2, handled as the node-penalty rows by every step (rows pen_start..rows-1).
    // They stay rows with exact pins; rows with w = 0 carry no loss and are dropped.
    for (const auto& q : in.quad_rows) {
        if (static_cast<int>(q.m.size()) != k) throw std::invalid_argument("quad_rows: m must have one value per clone");
        for (double x : q.m)
            if (!std::isfinite(x)) throw std::invalid_argument("quad_rows: m must be finite");
        if (!(q.weight >= 0.0) || !std::isfinite(q.weight) || !std::isfinite(q.target))
            throw std::invalid_argument("quad_rows: weight must be finite and nonnegative, target finite");
        if (q.weight == 0.0) continue;
        for (int v = 0; v < k; ++v) row[v] = q.m[v] - (in.parent[v] < 0 ? 0.0 : q.m[in.parent[v]]);
        push_row(row);
        mu.push_back(q.target);
        pen_w.push_back(q.weight);
    }
    if (!in.mean_copy_number.empty()) chat_seg = in.mean_copy_number;
    chat.resize(n);
    for (int i = 0; i < n; ++i) {
        chat[i] = chat_seg[in.segment[i]];
        if (!(chat[i] > 0.0)) throw std::invalid_argument("mean copy number of segment " + std::to_string(in.segment[i]) + " is not positive");
    }
    ET = E.transpose();
    rows = E.rows;
    // weight of the squared loss on each state row: w_s of its segment
    wrow.assign(rows - n, 1.0);  // state rows, then penalty rows (their w_j)
    if (!in.segment_weight.empty()) {
        if (static_cast<int>(in.segment_weight.size()) != ell) throw std::invalid_argument("segment_weight must have one entry per segment");
        for (int s = 0; s < ell; ++s) {
            if (!(in.segment_weight[s] > 0.0)) throw std::invalid_argument("segment_weight must be positive");
            for (int r = seg_start[s]; r < seg_start[s + 1]; ++r) wrow[r - n] = in.segment_weight[s];
        }
    }
    for (size_t j = 0; j < pen_w.size(); ++j) wrow[pen_start - n + j] = pen_w[j];

    // Penalty per row of E: rho, or kappa times the curvature of the row's loss
    // (SNV i: d / (hat c^2 p (1 - p)) at p = v / d clamped to [0.05, 0.95]; segment rows: 2).
    // The clamp keeps the curvature of a row with (almost) no variant or no reference reads at
    // most 20 d / hat c^2 (about 1 / delta, not d / (v + 1/2), times the curvature of a typical
    // row): unclamped, such a row has curvature of order d^2, the largest rho and the damping
    // sigma of its clones follow it, and the penalty is not invariant to the scale of the reads.
    // A diagonal penalty R is ADMM on the rescaled constraint R^(1/2)(y, g) = R^(1/2) E f.
    // A row of weight rw (Instance::row_weight) has rw times this curvature (the Hessian of rw L_i is rw times that of
    // L_i): d is replaced by rw d, p is unchanged. Binomial and read-error rows get it from their scaled reads, so that
    // they are the rows with the reads rw v, rw d exactly; beta-binomial rows (unscaled reads) by the factor. A row of
    // weight 0 has no reads and takes the curvature of a row without reads (d = 1, p = 1/2), so its penalty is positive.
    std::vector<double> row_abs(rows, 0.0);
    sigma.assign(k, 0.0);
    for (int r = 0; r < rows; ++r) {
        for (int p = E.ptr[r]; p < E.ptr[r + 1]; ++p) row_abs[r] += std::abs(E.val[p]);
    }
    std::vector<double> curv(rows);
    for (int i = 0; i < n; ++i) {
        constexpr double kPMin = 0.05;
        const double cw = any_rw && any_bb && std::isfinite(sp[i]) ? rw[i] : 1.0;
        double p = total[i] > 0.0 ? variant[i] / total[i] : 0.5;
        p = std::min(std::max(p, kPMin), 1.0 - kPMin);
        curv[i] = (total[i] > 0.0 ? cw * total[i] : 1.0) / (chat[i] * chat[i] * p * (1.0 - p));
    }
    for (int r = n; r < rows; ++r) curv[r] = 2.0 * wrow[r - n];
    kappa = opt.kappa < 0.0 ? predicted_kappa(E, curv, row_abs, root) : opt.kappa;
    rho.assign(rows, opt.rho);
    if (kappa > 0.0) {
        for (int r = 0; r < rows; ++r) rho[r] = kappa * curv[r];
    }

    // Damping (19), sigma_v = sum_j rho_j |e_jv| sum_w |e_jw|.
    for (int v = 0; v < k; ++v) {
        for (int p = ET.ptr[v]; p < ET.ptr[v + 1]; ++p) sigma[v] += rho[ET.idx[p]] * std::abs(ET.val[p]) * row_abs[ET.idx[p]];
        if (exact && !(sigma[v] > 0.0) && std::find(pin_entry.begin(), pin_entry.end(), v) != pin_entry.end()) { sigma[v] = 1.0; continue; }  // fixed
        if (!(sigma[v] > 0.0)) throw std::invalid_argument("clone " + std::to_string(v) + " does not differ from its parent");
    }

    // f-update (20) by TSDDP with weights sigma/2 and the root frequency fixed at 1.
    vertex_map.assign(k, 0);
    for (int v = 0; v < k; ++v) vertex_map[v] = tree.add_vertex(v);
    for (int v = 0; v < k; ++v) {
        if (in.parent[v] >= 0) tree.add_edge(vertex_map[in.parent[v]], vertex_map[v]);
    }
    target.assign(1, std::vector<double>(k, 0.0));
    weight.assign(1, std::vector<double>(k));
    for (int v = 0; v < k; ++v) weight[0][v] = sigma[v] / 2.0;
    tsddp = std::make_unique<L2Solver::BasicSolver<double>>(tree, vertex_map, target, weight, root);
    tsddp->set_fix_root_frequency(true);
    tsddp->initialize();

    if (exact) {  // components of the tree cut above the pinned nodes, one projection solver per component
        std::vector<char> pinned(k, 0);
        for (int v : pin_entry) if (v >= 0) pinned[v] = 1;
        head.assign(k, root);
        for (int v : preorder) head[v] = (v == root || pinned[v]) ? v : head[parent[v]];
        std::vector<int> comp_of(k, -1);
        for (int v : preorder) {
            if (head[v] == v) { comp_of[v] = static_cast<int>(comps.size()); comps.emplace_back(); comps.back().h = v; }
            comps[comp_of[head[v]]].nodes.push_back(v);
        }
        {
            const size_t nc = comps.size();
            std::vector<double> Ppath(k), lo_c(nc), hi_c(nc);
            pin_iv_ptr.assign(1, 0);
            for (int i = 0; i < n; ++i) {
                std::fill(Ppath.begin(), Ppath.end(), 0.0);
                for (int p = E.ptr[i]; p < E.ptr[i + 1]; ++p) Ppath[E.idx[p]] = E.val[p];
                for (int j = 1; j < k; ++j) Ppath[preorder[j]] += Ppath[parent[preorder[j]]];
                std::fill(lo_c.begin(), lo_c.end(), INF);
                std::fill(hi_c.begin(), hi_c.end(), -INF);
                for (int v = 0; v < k; ++v) {
                    const int c = comp_of[head[v]];
                    lo_c[c] = std::min(lo_c[c], Ppath[v]);
                    hi_c[c] = std::max(hi_c[c], Ppath[v]);
                }
                for (size_t c = 0; c < nc; ++c) {
                    if (lo_c[c] == 0.0 && hi_c[c] == 0.0) continue;
                    pin_iv_comp.push_back(static_cast<int>(c));
                    pin_iv_lo.push_back(lo_c[c]);
                    pin_iv_hi.push_back(hi_c[c]);
                }
                pin_iv_ptr.push_back(static_cast<int>(pin_iv_comp.size()));
            }
        }
        for (auto& c : comps) {
            if (c.nodes.size() < 2) continue;
            const int kc = static_cast<int>(c.nodes.size());
            std::vector<int> loc(k, -1);
            for (int j = 0; j < kc; ++j) loc[c.nodes[j]] = j;
            c.vmap.assign(kc, 0);
            for (int j = 0; j < kc; ++j) c.vmap[j] = c.g.add_vertex(j);
            for (int j = 1; j < kc; ++j) c.g.add_edge(c.vmap[loc[parent[c.nodes[j]]]], c.vmap[j]);
            c.tgt.assign(1, std::vector<double>(kc, 0.0));
            c.wt.assign(1, std::vector<double>(kc, 0.0));
            for (int j = 0; j < kc; ++j) c.wt[0][j] = sigma[c.nodes[j]] / 2.0;
            c.solver = std::make_unique<L2Solver::BasicSolver<double>>(c.g, c.vmap, c.tgt, c.wt, 0);
            c.solver->set_fix_root_frequency(true);
            c.solver->initialize();
        }
    }

    sqrt_sigma.resize(k);
    sqrt_rho.resize(rows);
    for (int v = 0; v < k; ++v) sqrt_sigma[v] = std::sqrt(sigma[v]);
    for (int r = 0; r < rows; ++r) sqrt_rho[r] = std::sqrt(rho[r]);
    prox_r.resize(n); prox_v.resize(n); prox_dv.resize(n);
    for (int i = 0; i < n; ++i) {
        prox_r[i] = rho[i] * chat[i] * chat[i];
        prox_v[i] = variant[i];
        prox_dv[i] = total[i] - variant[i];
    }
    // a beta-binomial row of weight rw > 0: argmin_p rw L(p) + r/2 (p - w)^2 = argmin_p L(p) + (r / rw)/2 (p - w)^2
    if (any_rw && any_bb)
        for (int i = 0; i < n; ++i) if (std::isfinite(sp[i])) prox_r[i] /= rw[i];
    setup_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start).count();
}

Result PreparedSolver::Impl::run(const std::vector<double>& pen_targets, const Options& opt) {
    auto start = std::chrono::high_resolution_clock::now();
    if (pen_targets.size() != pen_row.size()) throw std::invalid_argument("one target per node_penalty entry is required");
    for (size_t j = 0; j < pen_row.size(); ++j) {
        if (!std::isfinite(pen_targets[j])) throw std::invalid_argument("node_penalty: weight must be finite and nonnegative, target finite");
        if (pen_row[j] >= 0) mu[pen_row[j]] = pen_targets[j];
    }
    // exact pins: the pinned values, P_x (the pinned frequency hanging below x inside its component) and the
    // mass m_h of each component (the sum of the usages of its nodes)
    std::vector<double> tpin(k, 0.0), Pfix(k, 0.0), mass(comps.size(), 0.0), f0, Ef0;
    std::vector<int> comp_idx(k, -1);
    // read-error rows: the interval of y_i over which h_i minimizes (the range of E_i f on the feasible set)
    std::vector<double> ylo_e, yhi_e;
    if (any_err) { ylo_e = row_mlo; yhi_e = row_mhi; }
    auto is_err = [&](int i) { return any_err && et[i] > 0.0; };
    // beta-binomial rows (a finite precision), with the row's rate and tangent point (0 without the read-error model)
    auto is_bb = [&](int i) { return any_bb && std::isfinite(sp[i]); };
    auto rate = [&](int i) { return any_err ? er[i] : 0.0; };
    auto tpt = [&](int i) { return any_err ? et[i] : 0.0; };
    // the weight of a beta-binomial row (1 without row weights; the other rows carry theirs in their scaled reads)
    auto bbw = [&](int i) { return any_rw ? rw[i] : 1.0; };
    auto bb_d = [&](int i, double p) { return bbw(i) * bb_dloss(p, variant[i], total[i], sp[i], rate(i), tpt(i)); };
    if (exact) {
        std::vector<char> pinned(k, 0);
        for (size_t j = 0; j < pin_entry.size(); ++j)
            if (pin_entry[j] >= 0) { tpin[pin_entry[j]] = pen_targets[j]; pinned[pin_entry[j]] = 1; }
        for (int v = 0; v < k; ++v) {
            if (!pinned[v]) continue;
            for (int y = parent[v];; y = parent[y]) { Pfix[y] += tpin[v]; if (head[y] == y) break; }
        }
        std::vector<double> u0(k, 0.0);
        for (size_t c = 0; c < comps.size(); ++c) {
            const int h = comps[c].h;
            for (int x : comps[c].nodes) comp_idx[x] = static_cast<int>(c);
            mass[c] = (h == root ? 1.0 : tpin[h]) - Pfix[h];
            if (mass[c] < -1e-9) {
                Result bad;
                bad.loss = INF; bad.lower_bound = -INF; bad.iterations = 0; bad.anderson_accepted = bad.anderson_rejected = 0;
                bad.kappa = kappa; bad.converged = false; bad.pins_infeasible = true; bad.runtime_ms = 0.0;
                return bad;
            }
            if (mass[c] < kMassFloor) mass[c] = 0.0;  // below the floor: fixed (its nodes at P_x)
            u0[h] = mass[c];
        }
        f0 = u0;
        for (int j = k - 1; j > 0; --j) f0[parent[preorder[j]]] += f0[preorder[j]];
        Ef0.resize(rows);
        E.multiply(f0, Ef0);
    }
    // f-update with exact pins: projection (weights sigma/2) onto the pinned polytope, component by component;
    // in a component with head h the free frequencies are f_x = P_x + m_h g_x with g a frequency vector of the
    // component tree with root frequency 1 (a uniform factor m_h^2 on the weights does not move the argmin)
    auto project_pinned = [&](const std::vector<double>& tg, std::vector<double>& out) {
        out.assign(k, 0.0);
        for (size_t c = 0; c < comps.size(); ++c) {
            auto& C = comps[c];
            out[C.h] = C.h == root ? 1.0 : tpin[C.h];
            const int kc = static_cast<int>(C.nodes.size());
            if (kc < 2) continue;
            if (!(mass[c] > 0.0)) {
                for (int j = 1; j < kc; ++j) out[C.nodes[j]] = Pfix[C.nodes[j]];
                continue;
            }
            C.tgt[0][0] = 1.0;
            for (int j = 1; j < kc; ++j) C.tgt[0][j] = (tg[C.nodes[j]] - Pfix[C.nodes[j]]) / mass[c];
            C.solver->update_frequency_matrix(C.tgt);
            C.solver->solve();
            for (int j = 1; j < kc; ++j) out[C.nodes[j]] = Pfix[C.nodes[j]] + mass[c] * C.solver->frequencies[0][j];
        }
    };
    // usages rescaled to the simplex (or, with exact pins, each component to its mass)
    auto normalize_u = [&](std::vector<double>& u) {
        if (!exact) {
            double total = 0.0;
            for (double x : u) total += x;
            if (!(total > 0.0)) {  // nothing left to rescale: all mass on the root (as on a head below)
                std::fill(u.begin(), u.end(), 0.0);
                u[root] = 1.0;
                return;
            }
            for (double& x : u) x /= total;
            return;
        }
        std::vector<double> cs(comps.size(), 0.0);
        for (int v = 0; v < k; ++v) cs[comp_idx[v]] += u[v];
        for (int v = 0; v < k; ++v) {
            const int c = comp_idx[v];
            u[v] = cs[c] > 0.0 ? u[v] * (mass[c] / cs[c]) : (v == comps[c].h ? mass[c] : 0.0);
        }
    };

    auto f_from_u = [&](const std::vector<double>& u) {
        std::vector<double> f(u);
        for (int j = k - 1; j > 0; --j) f[parent[preorder[j]]] += f[preorder[j]];
        return f;
    };
    auto u_from_f = [&](const std::vector<double>& f) {
        std::vector<double> u(f);
        for (int v = 0; v < k; ++v) {
            if (parent[v] >= 0) u[parent[v]] -= f[v];
        }
        return u;
    };

    // Total loss (3) of the usages of f.
    std::vector<double> Ef_buf(rows);
    auto loss = [&](const std::vector<double>& f) {
        E.multiply(f, Ef_buf);
        double L = 0.0;
        for (int i = 0; i < n; ++i)
            L += is_bb(i)  ? bbw(i) * bb_loss(Ef_buf[i] / chat[i], variant[i], total[i], sp[i], rate(i), tpt(i))
               : is_err(i) ? err_loss(Ef_buf[i] / chat[i], variant[i], total[i], er[i], et[i])
                           : binomial_loss(Ef_buf[i] / chat[i], variant[i], total[i]);
        for (int r = n; r < rows; ++r) L += wrow[r - n] * (Ef_buf[r] - mu[r - n]) * (Ef_buf[r] - mu[r - n]);
        return L;
    };

    // Lower bound d(beta) (24).
    std::vector<double> psi(k), path(k), gs;
    auto dual_value = [&](const std::vector<double>& beta) {
        double d = 0.0;
        for (int i = 0; i < n; ++i)
            // row weight rw > 0: min_y rw L(y) - beta y = rw min_y [L(y) - (beta / rw) y] = rw h_i(beta / rw)
            d += is_bb(i)  ? bbw(i) * h_snv_bb(beta[i] / bbw(i), chat[i], variant[i], total[i], sp[i], rate(i), tpt(i),
                                               is_err(i) ? ylo_e[i] : 0.0, is_err(i) ? yhi_e[i] : chat[i])
               : is_err(i) ? h_snv_err(beta[i], chat[i], variant[i], total[i], er[i], et[i], ylo_e[i], yhi_e[i])
                           : h_snv(beta[i], chat[i], variant[i], total[i]);
        for (int s = 0; s < ell; ++s) {
            gs.assign(seg_start[s + 1] - seg_start[s], 0.0);
            for (int r = seg_start[s]; r < seg_start[s + 1]; ++r) gs[r - seg_start[s]] = mu[r - n] + beta[r] / (2.0 * wrow[r - n]);
            project_simplex(gs);
            for (int r = seg_start[s]; r < seg_start[s + 1]; ++r) {
                double g = gs[r - seg_start[s]];
                d += wrow[r - n] * (g - mu[r - n]) * (g - mu[r - n]) - beta[r] * g;
            }
        }
        // node-penalty and quad rows: min over y of w (y - t)^2 - beta y = -beta t - beta^2 / (4 w) (w > 0: rows of
        // weight 0 are dropped)
        for (int r = pen_start; r < rows; ++r) d += -beta[r] * mu[r - n] - beta[r] * beta[r] / (4.0 * wrow[r - n]);
        ET.multiply(beta, psi);
        double best = INF;
        for (int v : preorder) {
            path[v] = psi[v] + (parent[v] < 0 ? 0.0 : path[parent[v]]);
            best = std::min(best, path[v]);
        }
        if (!exact) {
            d += best;
        } else {
            // min of psi . f over the pinned polytope: sum over components of m_h times the smallest path sum in it
            std::vector<double> mn(comps.size(), INF);
            for (int v = 0; v < k; ++v) mn[comp_idx[v]] = std::min(mn[comp_idx[v]], path[v]);
            for (size_t c = 0; c < comps.size(); ++c) if (mass[c] > 0.0) d += mass[c] * mn[c];
        }
        // d(beta) is finite for every beta (each term is the minimum of a proper convex function over a compact
        // set); a non-finite value is a numerical failure (a log of 0 or an overflow), and +inf would certify any
        // point: report no bound instead
        return std::isfinite(d) ? d : -INF;
    };

    // Dilution (25), of f with its usages first clipped at 0 and rescaled (each component to its mass with exact
    // pins). The f-update returns frequencies that satisfy the sum condition only up to rounding (the tree solver
    // divides by weights sigma that can span many orders of magnitude), so the clip makes the point whose loss is
    // the upper bound exactly feasible; it moves f only by that rounding. A non-finite f is a numerical failure,
    // not rounding: it is returned as NaN, so its loss is NaN and the run cannot report convergence on it.
    auto dilute = [&](const std::vector<double>& f_in) {
        std::vector<double> f(f_in);
        for (double x : f) {
            if (!std::isfinite(x)) return std::vector<double>(k, std::numeric_limits<double>::quiet_NaN());
        }
        {
            std::vector<double> u = u_from_f(f);
            bool neg = false;
            for (double& x : u) if (x < 0.0) { x = 0.0; neg = true; }
            if (neg) { normalize_u(u); f = f_from_u(u); }
        }
        E.multiply(f, Ef_buf);
        double theta = 1.0;
        if (exact) {  // toward f0 (every component's mass on its head), which keeps the pins
            for (int i = 0; i < n; ++i) {
                if (Ef_buf[i] > chat[i] && !is_err(i)) theta = Ef0[i] >= chat[i] ? 0.0 : std::min(theta, (chat[i] - Ef0[i]) / (Ef_buf[i] - Ef0[i]));
            }
            std::vector<double> fd(f);
            for (int v = 0; v < k; ++v) fd[v] = theta * f[v] + (1.0 - theta) * f0[v];
            return fd;
        }
        for (int i = 0; i < n; ++i) {
            if (Ef_buf[i] > 0.0 && !is_err(i)) theta = std::min(theta, chat[i] / Ef_buf[i]);
        }
        std::vector<double> fd(f);
        for (double& x : fd) x *= theta;
        fd[root] += 1.0 - theta;
        return fd;
    };

    // Better usages for the upper bound: exponentiated-gradient steps on u over the simplex,
    // u_v <- u_v exp(-eta (g_v - <u, g>)) normalized, with g = dL/du. They act on a log scale,
    // so a clone whose usage is orders of magnitude too small (an SNV with reads and frequency
    // near 0) recovers in one step. Steps are kept only if they lower L, so L stays the loss of
    // feasible usages and the certificate is unchanged; the ADMM iterates are not touched.
    std::vector<double> grow(rows), gf(k), gu(k);
    // grow = gradient of the loss with respect to the rows E f
    auto row_gradient = [&](const std::vector<double>& f) {
        E.multiply(f, Ef_buf);
        for (int i = 0; i < n; ++i) {
            double y = Ef_buf[i];
            if (is_bb(i)) { grow[i] = bb_d(i, y / chat[i]) / chat[i]; continue; }
            if (is_err(i)) { grow[i] = err_dloss(y / chat[i], variant[i], total[i], er[i], et[i]) / chat[i]; continue; }
            // a term without reads contributes nothing (avoids 0/0 when y_i = 0 or y_i = hat c_i)
            grow[i] = (variant[i] > 0 ? -variant[i] / y : 0.0) +
                      (total[i] > variant[i] ? (total[i] - variant[i]) / (chat[i] - y) : 0.0);
        }
        for (int r = n; r < rows; ++r) grow[r] = 2.0 * wrow[r - n] * (Ef_buf[r] - mu[r - n]);
    };
    auto polish = [&](std::vector<double>& f, double& Lf) {
        std::vector<double> u = u_from_f(f);
        for (double& x : u) x = std::max(x, 0.0);
        if (!std::isfinite(Lf)) {  // an SNV with reads has frequency 0: give every clone a tiny usage
            for (double& x : u) x = (1.0 - 1e-9) * x + 1e-9 / k;
            if (exact) normalize_u(u);
            f = f_from_u(u);
            Lf = loss(f);
            if (!std::isfinite(Lf)) return;
        }
        for (int step = 0; step < opt.polish_steps; ++step) {
            row_gradient(f);
            ET.multiply(grow, gf);
            for (int j = 0; j < k; ++j) {  // dL/du_v: sum of dL/df_w over w on the path from the root to v
                int v = preorder[j];
                gu[v] = gf[v] + (parent[v] < 0 ? 0.0 : gu[parent[v]]);
            }
            double mean = 0.0, spread = 0.0;
            for (int v = 0; v < k; ++v) mean += u[v] * gu[v];
            for (int v = 0; v < k; ++v) if (u[v] > 0.0) spread = std::max(spread, std::abs(gu[v] - mean));
            if (!(spread > 0.0) || !std::isfinite(spread)) return;
            bool accepted = false;
            for (double c = 5.0; c > 1e-6; c /= 2.0) {  // the largest change of log u_v is c
                std::vector<double> u2(k);
                for (int v = 0; v < k; ++v) u2[v] = u[v] * std::exp(-c / spread * (gu[v] - mean));
                normalize_u(u2);
                std::vector<double> f2 = f_from_u(u2);
                double L2 = loss(f2);
                if (L2 < Lf) { u = u2; f = f2; Lf = L2; accepted = true; break; }
            }
            if (!accepted) return;
        }
    };

    // Algorithm 1.
    std::vector<double> f = f_from_u(std::vector<double>(k, 1.0 / k));
    std::vector<double> lam(rows, 0.0), Ef(rows), z(rows), yg(rows), q(rows), ETq(k), beta(rows), w;
    if (!opt.initial_usages.empty()) {
        if (static_cast<int>(opt.initial_usages.size()) != k) throw std::invalid_argument("initial_usages must have one entry per clone");
        // usages clipped below at a small floor (an SNV with variant reads needs a positive
        // frequency) and normalized to sum to 1
        std::vector<double> u0(k);
        double sum = 0.0;
        for (int v = 0; v < k; ++v) sum += (u0[v] = std::max(opt.initial_usages[v], 1e-6));
        for (double& x : u0) x /= sum;
        f = f_from_u(u0);
    }
    // warm start from the state of an earlier run (not with exact pins)
    const WarmState& ws = opt.initial_state;
    const bool has_state = !exact && (!ws.frequencies.empty() || !ws.multipliers.empty() || !ws.prox.empty());
    if (has_state && !ws.frequencies.empty()) {
        if (static_cast<int>(ws.frequencies.size()) != k) throw std::invalid_argument("initial_state: frequencies must have one entry per clone");
        f = ws.frequencies;
    }
    if (has_state && static_cast<int>(ws.multipliers.size()) > rows) throw std::invalid_argument("initial_state: more multipliers than rows");
    if (has_state && static_cast<int>(ws.prox.size()) > n) throw std::invalid_argument("initial_state: more prox entries than SNV rows");
    if (exact) { std::vector<double> fp; project_pinned(f, fp); f = fp; }
    E.multiply(f, Ef);
    if (!opt.initial_usages.empty() || has_state) {
        // lambda = grad L(E f) / rho: the y-update is then at its fixed point y = E f
        for (int i = 0; i < n; ++i) {
            if (is_bb(i) && is_err(i)) { lam[i] = bb_d(i, Ef[i] / chat[i]) / chat[i] / rho[i]; continue; }
            if (is_err(i)) { lam[i] = err_dloss(Ef[i] / chat[i], variant[i], total[i], er[i], et[i]) / chat[i] / rho[i]; continue; }
            // the VAF clipped to [1 / (2 (d + 1)), 1 - 1 / (2 (d + 1))], the resolution of the reads: a
            // clone whose starting usage is 0 would otherwise give a huge multiplier that ADMM cannot undo
            // (d: the reads of one SNV, total / row_snvs for a row that sums several)
            const double lo = 0.5 / (clip_depth[i] + 1.0);
            const double pi = std::min(std::max(Ef[i] / chat[i], lo), 1.0 - lo);
            const double g = (is_bb(i) ? bb_d(i, pi) : -variant[i] / pi + (total[i] - variant[i]) / (1.0 - pi)) / chat[i];
            lam[i] = g / rho[i];
        }
        for (int r = n; r < rows; ++r) lam[r] = 2.0 * wrow[r - n] * (Ef[r] - mu[r - n]) / rho[r];
    }
    if (has_state) {
        for (size_t r = 0; r < ws.multipliers.size(); ++r)
            if (std::isfinite(ws.multipliers[r])) lam[r] = ws.multipliers[r] / rho[r];
    }
    // exact pins: an SNV row whose nodes all have fixed frequencies (pinned, the root, or in a component of mass
    // 0) has a constant E f. Its y stays at E f and its multiplier at the gradient there (the optimal ones), so
    // that ADMM does not spend iterations converging a multiplier the solution cannot move. A constant row with
    // an infinite loss (variant reads at frequency 0, or reference reads at VAF 1) makes the pins infeasible.
    std::vector<int> const_rows;
    if (exact) {
        // Every SNV row ranges over an interval on the pinned polytope: with P_i(x) the sum of e_iv over the
        // ancestors-or-self v of x, E_i f = sum_x u_x P_i(x), and the usages of a component sum to its mass, so
        // E_i f lies in [sum_c m_c min_{x in c} P_i(x), sum_c m_c max_{x in c} P_i(x)]. If that interval misses
        // the VAFs of finite loss (variant reads and E_i f <= 0 throughout, reference reads and E_i f >= hat c_i
        // throughout, or E_i f > hat c_i throughout with any reads: binomial_loss is +inf at a VAF above 1 also on
        // a row without reference reads, where no log term sees it), the loss is infinite at every point that keeps
        // the pins: the pins are infeasible. The last test compares the VAF ylo / hat c_i with 1 as binomial_loss
        // and the constant-row test below do, without slack: a VAF of exactly 1 is feasible, any excess is not.
        // (This covers the constant rows below; rows that are each finite somewhere but not all at one point
        // are not detected here: ADMM then ends with an infinite loss and converged false.)
        for (int i = 0; i < n; ++i) {
            if (E.ptr[i] == E.ptr[i + 1]) {  // E_i f = 0: the loss is finite only without variant reads,
                if (is_err(i)) ylo_e[i] = yhi_e[i] = 0.0;  // which the preparation enforces
                continue;
            }
            double ylo = 0.0, yhi = 0.0;  // components not listed have P_i = 0 throughout
            for (int q = pin_iv_ptr[i]; q < pin_iv_ptr[i + 1]; ++q) {
                const int c = pin_iv_comp[q];
                if (!(mass[c] > 0.0)) continue;
                ylo += mass[c] * pin_iv_lo[q];
                yhi += mass[c] * pin_iv_hi[q];
            }
            if (is_err(i)) {  // finite everywhere: never infeasible; h_i minimizes over this range
                ylo_e[i] = ylo;
                yhi_e[i] = yhi;
                continue;
            }
            if ((variant[i] > 0 && !(yhi > 0.0)) || (total[i] > variant[i] && !(ylo < chat[i])) || ylo / chat[i] > 1.0) {
                Result bad;
                bad.loss = INF; bad.lower_bound = -INF; bad.iterations = 0; bad.anderson_accepted = bad.anderson_rejected = 0;
                bad.kappa = kappa; bad.converged = false; bad.pins_infeasible = true; bad.runtime_ms = 0.0;
                return bad;
            }
        }
        std::vector<char> fixed(k, 0);
        for (int v = 0; v < k; ++v) fixed[v] = head[v] == v || !(mass[comp_idx[v]] > 0.0);
        for (int i = 0; i < n; ++i) {
            bool c = true;
            for (int p = E.ptr[i]; p < E.ptr[i + 1] && c; ++p) c = E.val[p] == 0.0 || fixed[E.idx[p]];
            if (!c) continue;
            const double pi = Ef[i] / chat[i];
            if (is_err(i)) {
                lam[i] = (is_bb(i) ? bb_d(i, pi) : err_dloss(pi, variant[i], total[i], er[i], et[i])) / chat[i] / rho[i];
                const_rows.push_back(i);
                continue;
            }
            if ((variant[i] > 0 && !(pi > 0.0)) || (total[i] > variant[i] && !(pi < 1.0)) || pi > 1.0) {  // as binomial_loss
                Result bad;
                bad.loss = INF; bad.lower_bound = -INF; bad.iterations = 0; bad.anderson_accepted = bad.anderson_rejected = 0;
                bad.kappa = kappa; bad.converged = false; bad.pins_infeasible = true; bad.runtime_ms = 0.0;
                return bad;
            }
            const double g = (is_bb(i) ? bb_d(i, pi) : (variant[i] > 0 ? -variant[i] / pi : 0.0) + (total[i] > variant[i] ? (total[i] - variant[i]) / (1.0 - pi) : 0.0)) / chat[i];
            lam[i] = g / rho[i];
            const_rows.push_back(i);
        }
    }

    Result res;
    res.converged = false;
    std::vector<double> fd;
    double L = INF, d = -INF, prev_gap = INF, best_L = INF;
    std::vector<double> best_f;
    int t = 0;
    std::vector<double> pprev(n, -1.0);  // previous y_i / hat c_i, the start of the next y-update
    if (any_err)  // rows with the extended loss: no previous value is NaN (any real p is a valid start)
        for (int i = 0; i < n; ++i) if (et[i] > 0.0) pprev[i] = std::numeric_limits<double>::quiet_NaN();
    if (has_state) {
        for (size_t i = 0; i < ws.prox.size(); ++i)
            if (ws.prox[i] > 0.0 && ws.prox[i] < 1.0) pprev[i] = ws.prox[i];
    }
    // the y-update in the variable p = y / hat c: argmin binomial_loss(p) + r/2 (p - w)^2 with
    // r = rho hat c^2 and w = z / hat c; r, v and d - v are fixed, w changes every iteration
    std::vector<double> prox_w(n), prox_p(n);
    std::vector<unsigned char> prox_done(n);
    // Anderson acceleration (type II, Walker and Ni 2011) with a safeguard: an extrapolated state
    // is kept only if its residual is no larger than that of the last accepted state.
    std::vector<double> aa_xf(f), aa_xlam(lam), aa_gf, aa_glam, aa_pgf, aa_pglam, aa_r(k + rows);
    if (opt.anderson_memory > kMaxAnderson) throw std::invalid_argument("anderson_memory must be at most " + std::to_string(kMaxAnderson));
    const int aa_M = std::max(opt.anderson_memory, 0);
    std::vector<double> aa_dg(static_cast<size_t>(aa_M) * (k + rows)), aa_dr(static_cast<size_t>(aa_M) * (k + rows)), aa_gram(aa_M * aa_M), aa_b(aa_M), aa_pr(k + rows);
    int aa_head = 0, aa_count = 0;
    bool aa_has_prev = false, aa_trial = false;
    double aa_ref_norm = INF;
    res.anderson_accepted = res.anderson_rejected = 0;
    while (t < opt.max_iterations) {
        for (int r = 0; r < rows; ++r) z[r] = Ef[r] + lam[r];
        for (int i = 0; i < n; ++i) prox_w[i] = z[i] / chat[i];
        if (any_bb) {
            // beta-binomial rows by bb_prox from the previous value (the digamma evaluations do not vectorize, so
            // there is no separate fast path: from a warm start the safeguarded Newton steps stop after a few
            // steps); the others as below, row by row
            if (opt.warm_prox && !any_err) binomial_prox_fast(n, prox_r.data(), prox_w.data(), prox_v.data(), prox_dv.data(), pprev.data(), prox_p.data(), prox_done.data());
            if (opt.warm_prox && any_err) err_prox_fast(n, prox_r.data(), prox_w.data(), prox_v.data(), prox_dv.data(), er.data(), et.data(), pprev.data(), prox_p.data(), prox_done.data());
            const double nan = std::numeric_limits<double>::quiet_NaN();
            for (int i = 0; i < n; ++i) {
                if (is_bb(i)) pprev[i] = bb_prox(prox_r[i], prox_w[i], variant[i], total[i], sp[i], rate(i), tpt(i), opt.warm_prox ? pprev[i] : nan);
                else if (is_err(i)) pprev[i] = opt.warm_prox && prox_done[i] ? prox_p[i] : err_prox(prox_r[i], prox_w[i], variant[i], total[i], er[i], et[i], opt.warm_prox ? pprev[i] : nan);
                else pprev[i] = opt.warm_prox && prox_done[i] ? prox_p[i] : binomial_prox(prox_r[i], prox_w[i], variant[i], total[i], opt.warm_prox ? pprev[i] : -1.0);
            }
        } else if (any_err) {
            // rows with the extended loss by their own prox; the others (tangent point 0) by the safeguarded binomial prox
            if (opt.warm_prox) err_prox_fast(n, prox_r.data(), prox_w.data(), prox_v.data(), prox_dv.data(), er.data(), et.data(), pprev.data(), prox_p.data(), prox_done.data());
            for (int i = 0; i < n; ++i) {
                if (et[i] > 0.0) pprev[i] = opt.warm_prox && prox_done[i] ? prox_p[i] : err_prox(prox_r[i], prox_w[i], variant[i], total[i], er[i], et[i], opt.warm_prox ? pprev[i] : std::numeric_limits<double>::quiet_NaN());
                else pprev[i] = binomial_prox(prox_r[i], prox_w[i], variant[i], total[i], opt.warm_prox ? pprev[i] : -1.0);
            }
        } else if (opt.warm_prox) {
            binomial_prox_fast(n, prox_r.data(), prox_w.data(), prox_v.data(), prox_dv.data(), pprev.data(), prox_p.data(), prox_done.data());
            for (int i = 0; i < n; ++i) {
                pprev[i] = prox_done[i] ? prox_p[i] : binomial_prox(prox_r[i], prox_w[i], variant[i], total[i], pprev[i]);
            }
        } else {
            for (int i = 0; i < n; ++i) pprev[i] = binomial_prox(prox_r[i], prox_w[i], variant[i], total[i], -1.0);
        }
        for (int i = 0; i < n; ++i) yg[i] = chat[i] * pprev[i];
        for (int s = 0; s < ell; ++s) {
            w.assign(seg_start[s + 1] - seg_start[s], 0.0);
            const double rs = rho[seg_start[s]];  // constant within a segment
            for (int r = seg_start[s]; r < seg_start[s + 1]; ++r) w[r - seg_start[s]] = (2.0 * wrow[r - n] * mu[r - n] + rs * z[r]) / (2.0 * wrow[r - n] + rs);
            project_simplex(w);
            for (int r = seg_start[s]; r < seg_start[s + 1]; ++r) yg[r] = w[r - seg_start[s]];
        }
        // node-penalty and quad rows: argmin w (y - t)^2 + rho/2 (y - z)^2
        for (int r = pen_start; r < rows; ++r) yg[r] = (2.0 * wrow[r - n] * mu[r - n] + rho[r] * z[r]) / (2.0 * wrow[r - n] + rho[r]);
        // over-relaxation: (y, g) is replaced by alpha (y, g) + (1 - alpha) E f in the f- and lambda-updates
        if (opt.alpha != 1.0) {
            for (int r = 0; r < rows; ++r) yg[r] = opt.alpha * yg[r] + (1.0 - opt.alpha) * Ef[r];
        }
        for (int r : const_rows) yg[r] = Ef[r];
        for (int r = 0; r < rows; ++r) q[r] = rho[r] * (Ef[r] - yg[r] + lam[r]);
        ET.multiply(q, ETq);
        for (int v = 0; v < k; ++v) target[0][v] = f[v] - ETq[v] / sigma[v];
        if (exact) {
            project_pinned(target[0], f);
        } else {
            tsddp->update_frequency_matrix(target);
            tsddp->solve();
            f = tsddp->frequencies[0];
        }
        E.multiply(f, Ef);
        for (int r = 0; r < rows; ++r) lam[r] += Ef[r] - yg[r];
        ++t;

        // (f, lam) is now g = T(x), one ADMM step from the previous state x. The certificate is
        // computed from g (its f solves the tree problem, so it is feasible); Anderson acceleration
        // may replace the state by an extrapolation of the recent g's.
        const std::vector<double>* cf = &f;
        const std::vector<double>* clam = &lam;
        if (opt.anderson_memory > 0) {
            const int D = k + rows, M = opt.anderson_memory;
            // residual r = g - x in the metric of the iteration: sqrt(sigma) on f, sqrt(rho) on lam
            double rn = 0.0;
            for (int v = 0; v < k; ++v) { aa_r[v] = sqrt_sigma[v] * (f[v] - aa_xf[v]); rn += aa_r[v] * aa_r[v]; }
            for (int r = 0; r < rows; ++r) { aa_r[k + r] = sqrt_rho[r] * (lam[r] - aa_xlam[r]); rn += aa_r[k + r] * aa_r[k + r]; }
            rn = std::sqrt(rn);
            if (aa_trial && !(rn <= aa_ref_norm)) {
                // the extrapolated point did worse than the last accepted one: take the plain step
                // from that point instead (its T value is aa_pg) and restart the history; the
                // certificate uses this iteration's g, which is feasible too
                ++res.anderson_rejected;
                aa_gf = f; aa_glam = lam;
                cf = &aa_gf; clam = &aa_glam;
                aa_count = 0; aa_has_prev = false; aa_trial = false;
                f = aa_pgf; lam = aa_pglam;
            } else {
                if (aa_trial) ++res.anderson_accepted;
                if (aa_has_prev) {
                    // New column of the ring buffer (differences with the previous accepted pair),
                    // fused with the new row of the Gram matrix and with dr_new . r_prev, in one pass.
                    // History is stored entry-major (entry j of all M slots is contiguous), so this
                    // pass and the extrapolation below read memory sequentially.
                    const int slot = aa_head;
                    const int old = aa_count < M ? aa_count : M - 1;  // columns kept besides the new one
                    std::vector<int> sl(old);
                    for (int c = 0; c < old; ++c) sl[c] = ((slot - 1 - c) % M + M) % M;
                    double row[kMaxAnderson] = {0.0};  // dot products of the new column with every slot
                    double cross = 0.0;
                    for (int j = 0; j < D; ++j) {
                        const double x = aa_r[j] - aa_pr[j];
                        double* drj = &aa_dr[static_cast<size_t>(j) * M];
                        drj[slot] = x;
                        cross += x * aa_pr[j];
                        for (int c = 0; c < M; ++c) row[c] += x * drj[c];
                    }
                    for (int v = 0; v < k; ++v) aa_dg[static_cast<size_t>(v) * M + slot] = f[v] - aa_pgf[v];
                    for (int r = 0; r < rows; ++r) aa_dg[static_cast<size_t>(k + r) * M + slot] = lam[r] - aa_pglam[r];
                    // b_a = dr_a . r: r = r_prev + dr_new, so b_a += G(a, new) for the kept columns
                    const double self = row[slot];
                    aa_gram[slot * M + slot] = self;
                    aa_b[slot] = cross + self;
                    for (int c = 0; c < old; ++c) {
                        aa_gram[slot * M + sl[c]] = aa_gram[sl[c] * M + slot] = row[sl[c]];
                        aa_b[sl[c]] += row[sl[c]];
                    }
                    aa_head = (slot + 1) % M;
                    aa_count = old + 1;
                }
                aa_pgf = f; aa_pglam = lam; std::swap(aa_pr, aa_r); aa_has_prev = true; aa_ref_norm = rn;
                cf = &aa_pgf; clam = &aa_pglam;
                aa_trial = false;
                const int m = aa_count;
                if (m > 0) {
                    // gamma = argmin |r - dR gamma|^2 + reg |gamma|^2, then x = g - dG gamma
                    std::vector<int> sl(m);
                    for (int c = 0; c < m; ++c) sl[c] = ((aa_head - 1 - c) % M + M) % M;
                    std::vector<double> A(m * m), gam(m);
                    double tr = 0.0;
                    for (int a2 = 0; a2 < m; ++a2) {
                        for (int c = 0; c < m; ++c) A[a2 * m + c] = aa_gram[sl[a2] * M + sl[c]];
                        tr += A[a2 * m + a2];
                        gam[a2] = aa_b[sl[a2]];
                    }
                    for (int a2 = 0; a2 < m; ++a2) A[a2 * m + a2] += opt.anderson_reg * tr + 1e-300;
                    bool ok = true;  // Gaussian elimination with partial pivoting
                    for (int c = 0; c < m && ok; ++c) {
                        int piv = c;
                        for (int a2 = c + 1; a2 < m; ++a2) if (std::abs(A[a2 * m + c]) > std::abs(A[piv * m + c])) piv = a2;
                        if (!(std::abs(A[piv * m + c]) > 0.0)) { ok = false; break; }
                        if (piv != c) { for (int e = 0; e < m; ++e) std::swap(A[c * m + e], A[piv * m + e]); std::swap(gam[c], gam[piv]); }
                        for (int a2 = c + 1; a2 < m; ++a2) {
                            double fac = A[a2 * m + c] / A[c * m + c];
                            for (int e = c; e < m; ++e) A[a2 * m + e] -= fac * A[c * m + e];
                            gam[a2] -= fac * gam[c];
                        }
                    }
                    if (ok) {
                        for (int c = m - 1; c >= 0; --c) {
                            for (int e = c + 1; e < m; ++e) gam[c] -= A[c * m + e] * gam[e];
                            gam[c] /= A[c * m + c];
                        }
                        for (double x : gam) ok = ok && std::isfinite(x);
                    }
                    if (ok) {  // x = g - dG gamma, in one pass; slots not in use get weight 0
                        double gs[kMaxAnderson] = {0.0};
                        for (int a2 = 0; a2 < m; ++a2) gs[sl[a2]] = gam[a2];
                        for (int v = 0; v < k; ++v) {
                            const double* dgj = &aa_dg[static_cast<size_t>(v) * M];
                            double x = 0.0;
                            for (int c = 0; c < M; ++c) x += gs[c] * dgj[c];
                            f[v] -= x;
                        }
                        for (int r = 0; r < rows; ++r) {
                            const double* dgj = &aa_dg[static_cast<size_t>(k + r) * M];
                            double x = 0.0;
                            for (int c = 0; c < M; ++c) x += gs[c] * dgj[c];
                            lam[r] -= x;
                        }
                        aa_trial = true;
                    }
                }
            }
            if (aa_trial) E.multiply(f, Ef); else if (cf == &aa_gf) E.multiply(f, Ef);
            aa_xf = f; aa_xlam = lam;
        }

        // The certificate costs about as much as an iteration; evaluate it every check_every iterations.
        if (t % std::max(1, opt.check_every) != 0 && t < opt.max_iterations) continue;
        for (int r = 0; r < rows; ++r) beta[r] = rho[r] * (*clam)[r];
        fd = dilute(*cf);
        L = loss(fd);
        d = dual_value(beta);
        // Polish the usages only when the stopping rule fails without it and the gap stalls
        // (L is infinite, or the gap did not halve since the previous check).
        if (opt.polish_steps > 0 && !(std::isfinite(L) && L - d <= opt.eps) &&
            (!std::isfinite(L) || L - d > 0.5 * prev_gap)) polish(fd, L);
        // Any feasible point gives an upper bound: keep the best one found so far.
        if (L < best_L) { best_L = L; best_f = fd; } else if (std::isfinite(best_L)) { L = best_L; fd = best_f; }
        prev_gap = std::isfinite(L) ? L - d : INF;
        if (opt.verbose) spdlog::info("iteration {}: loss {}, lower bound {}, gap {}", t, L, d, L - d);
        // L(u) is +inf while an SNV with v_i > 0 has y_i(u) = 0; never stop then
        if (std::isfinite(L) && std::isfinite(d) && L - d <= opt.eps) { res.converged = true; break; }
    }

    res.frequencies = fd;
    res.usages = u_from_f(fd);
    if (opt.return_state) {  // the iterate the next iteration would start from
        res.state.frequencies = f;
        res.state.multipliers.resize(rows);
        for (int r = 0; r < rows; ++r) res.state.multipliers[r] = rho[r] * lam[r];
        res.state.prox = pprev;
    }
    res.loss = L;
    res.lower_bound = d;
    res.iterations = t;
    res.kappa = kappa;
    res.setup_ms = 0.0;
    res.runtime_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start).count();
    return res;
}

PreparedSolver::PreparedSolver(const Instance& instance, const Options& options) : impl(std::make_unique<Impl>(instance, options)) {}
PreparedSolver::~PreparedSolver() = default;
PreparedSolver::PreparedSolver(PreparedSolver&&) noexcept = default;
PreparedSolver& PreparedSolver::operator=(PreparedSolver&&) noexcept = default;
double PreparedSolver::setup_ms() const { return impl->setup_ms; }
int PreparedSolver::num_penalty_targets() const { return static_cast<int>(impl->pen_row.size()); }
Result PreparedSolver::run(const Options& options) { return impl->run(impl->init_targets, options); }
Result PreparedSolver::run(const std::vector<double>& penalty_targets, const Options& options) { return impl->run(penalty_targets, options); }

double snv_row_loss(double p, double v, double d, double s, double e, double tau, int deriv) {
    if (s <= kMaxPrecision) {
        if (deriv == 0) return bb_loss(p, v, d, s, e, tau);
        if (deriv == 1) return bb_dloss(p, v, d, s, e, tau);
        return bb_d2loss(p, v, d, s, e, tau);
    }
    if (tau > 0.0) {
        if (deriv == 0) return err_loss(p, v, d, e, tau);
        if (deriv == 1) return err_dloss(p, v, d, e, tau);
        return err_d2loss(p, v, d, e, tau);
    }
    if (deriv == 0) return binomial_loss(p, v, d);
    if (deriv == 1) return (v > 0 ? -v / p : 0.0) + (d > v ? (d - v) / (1.0 - p) : 0.0);
    return (v > 0 ? v / (p * p) : 0.0) + (d > v ? (d - v) / ((1.0 - p) * (1.0 - p)) : 0.0);
}

double snv_row_prox_bb(double r, double w, double v, double d, double s, double e, double tau) {
    return bb_prox(r, w, v, d, s, e, tau, std::numeric_limits<double>::quiet_NaN());
}

double snv_row_h_bb(double beta, double c, double v, double d, double s, double e, double tau, double ylo, double yhi) {
    return h_snv_bb(beta, c, v, d, s, e, tau, ylo, yhi);
}

Result solve(const Instance& instance, const Options& options) {
    auto start = std::chrono::high_resolution_clock::now();
    PreparedSolver prepared(instance, options);
    Result res = prepared.run(options);
    res.setup_ms = prepared.setup_ms();
    res.runtime_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start).count();
    return res;
}
};
