#ifndef COPY_NUMBER_ADMM_SOLVER_H
#define COPY_NUMBER_ADMM_SOLVER_H

#include <memory>
#include <tuple>
#include <utility>
#include <vector>

/*
 * fastppm-CN: linearized ADMM (Algorithm 1 of the fastppm-CN paper) for
 * copy-number-aware clonal regression with the binomial loss on SNVs (or, per
 * row, the read-error or beta-binomial loss: Instance::error_rate, precision),
 * the squared loss on copy-number state fractions and optional squared-loss rows
 * (Instance::node_penalty, Instance::quad_rows).
 *
 * Clones are 0..k-1. Equation numbers refer to the paper.
 */
namespace CopyNumberADMM {
    using State = std::pair<int, int>;  // allele-specific copy numbers (a, b)

    struct Instance {
        std::vector<int> parent;                       // parent[v], -1 at the root
        std::vector<std::vector<State>> states;        // states[s][v] = (a(v,s), b(v,s))
        std::vector<std::vector<int>> multiplicity;    // multiplicity[i][v] = m(v,i)
        std::vector<int> segment;                      // seg(i)
        std::vector<double> variant, total;            // v_i, d_i, real-valued reads with 0 <= v_i <= d_i
        // copy-number calls: per segment, (a, b, mu_{s,(a,b)}); states of C_s not listed get 0
        std::vector<std::vector<std::tuple<int, int, double>>> state_fractions;
        // hat c_s; if empty, hat c_s = sum over (a,b) of (a + b) mu_{s,(a,b)}
        std::vector<double> mean_copy_number;
        // w_s, the weight of the squared loss of segment s on the state fractions; if empty, w_s = 1
        std::vector<double> segment_weight;
        // optional squared loss sum_j w_j (f_{v_j} - t_j)^2 on the frequencies of chosen nodes, listed as
        // (v_j, t_j, w_j) with w_j >= 0 (same convention as the loss on state fractions: no factor 1/2).
        // f_v is the row e_v of the event matrix E, so each entry is one more squared-loss row.
        std::vector<std::tuple<int, double, double>> node_penalty;
        // read-error model (default empty: error rate 0 on every SNV row, the loss above). With error rate e > 0 a
        // read shows the variant with probability p = e + (1 - 2 e) y / hat c, and each of -log p and -log(1 - p) is
        // continued below e by its tangent at e: the loss of the row is then finite, convex and C^1 on all of R and
        // equals the binomial loss of p on 0 <= y <= hat c (where p lies in [e, 1 - e]). One entry: the rate of every
        // SNV row; n entries: one per SNV row (0 keeps the row's binomial loss with domain [0, hat c]). 0 <= e < 1/2.
        std::vector<double> error_rate;
        // the point tau below which -log is continued by its tangent (default empty: tau = error_rate on every row).
        // One entry or one per SNV row, 0 <= tau < 1/2, positive where error_rate is. A row with tau > 0 has the loss
        // v phi(e + (1 - 2e) y / hat c) + (d - v) phi(e + (1 - 2e) (1 - y / hat c)), phi = -log continued below tau by
        // its tangent at tau: finite, convex and C^1 on R. With e = 0 and tau > 0 it continues the binomial loss of
        // y / hat c itself (equal to it where both arguments are at least tau); tau = 0 (with e = 0) keeps it.
        std::vector<double> error_threshold;
        // beta-binomial loss (default empty: precision +inf on every SNV row, the binomial or read-error loss above).
        // With a finite precision s > 0 the row's loss is minus the log of the beta-binomial pmf of v given d with
        // mean p and precision s (Beta(s p, s (1 - p)) on the VAF), plus log binom(d, v):
        //   -[lnGamma(s p + v) - lnGamma(s p)] - [lnGamma(s (1 - p) + d - v) - lnGamma(s (1 - p))]
        //     + lnGamma(s + d) - lnGamma(s),
        // p = e + (1 - 2 e) y / hat c with the row's error_rate e. The constant (the last two terms) makes it tend
        // to the binomial loss -v log p - (d - v) log(1 - p) as s -> inf. Each bracket is convex in p; with a
        // positive error_threshold tau it is continued below tau (in p, or in 1 - p) by its tangent, so the loss is
        // finite, convex and C^1 on R; with tau = 0 the domain is 0 <= y <= hat c as for the binomial loss. One
        // entry: the precision of every SNV row; n entries: one per SNV row. +inf (the sentinel) keeps the row's
        // binomial or read-error loss bit-identical, so depth and BAF rows can keep it next to beta-binomial rows.
        // A precision above kMaxPrecision is +inf (the two losses then agree to rounding wherever s p and s (1 - p)
        // are far above d; above it s^2 in the second derivative would overflow).
        std::vector<double> precision;
        // the weight of each SNV row, e.g. the responsibility of the (SNV, profile) pair it holds (default empty: 1 on
        // every SNV row). The SNV term of the loss is the sum over rows i of row_weight[i] L_i(y_i), L_i the row's
        // binomial, read-error or beta-binomial loss above. One entry: the weight of every SNV row; n entries: one per
        // SNV row; finite and >= 0. Weight 1 keeps the row's loss bit-identical. For the binomial and read-error
        // losses a row of weight rw = row_weight[i] has rw L(y; v, d) = L(y; rw v, rw d) (both are linear in v and
        // d - v), so it is solved as the row with the reads rw v, rw d; the beta-binomial loss is not linear in the
        // reads, and its row keeps v, d and carries rw (loss, gradient, y-update and lower-bound term of rw L).
        // A row of weight 0 stays in the instance with loss 0: it is the row with the reads 0, 0 (bit for bit, also
        // for a beta-binomial row). Its domain is that of any row of the same loss (0 <= y_i <= hat c with tangent
        // point 0, all of R otherwise), so the problem is continuous in the weight at 0; the row still enters E (a
        // clone it alone distinguishes from its parent stays valid) and the exact-pin check of a VAF above 1.
        std::vector<double> row_weight;
        // optional squared-loss rows on arbitrary rows of E: sum_j w_j (y_j - t_j)^2 with y_j = sum_v m_j(v) u_v, listed
        // as (m_j, t_j, w_j): m_j has one value per clone (u-space coefficients, the convention of the SNV
        // multiplicities, so the row of E is m_j(v) - m_j(parent(v)), and node_penalty's f_v is the row with m_j = 1 on
        // the subtree of v), t_j finite and w_j finite and >= 0 (no factor 1/2, as node_penalty). Like the rows of
        // node_penalty they have no constraint set: a closed-form y-update, the lower-bound term
        // min_y w (y - t)^2 - beta y = -beta t - beta^2 / (4 w), curvature 2 w for kappa, a finite loss everywhere (no
        // effect on the dilution, and never a cause of infeasible exact pins). Unlike node_penalty they stay rows with
        // exact_pins, and their targets are fixed when the solver is prepared. A row of weight 0 has loss 0 and is
        // dropped: it does not enter E (a clone that only it distinguishes from its parent is rejected, as any clone
        // without rows).
        struct QuadRow {
            std::vector<double> m;
            double target = 0.0;
            double weight = 0.0;
        };
        std::vector<QuadRow> quad_rows;
        // optional, one entry per SNV row: the number of SNVs the row sums (a row whose reads are the sums of
        // several SNVs with the same segment and multiplicities: the same loss, as a function of f, as those SNVs'
        // rows). Empty: 1 for every row. Used only by the warm start's clip of the VAF (see Options::initial_usages),
        // so that it has the resolution of one SNV's reads, d_i / n_i, as for the unmerged rows.
        std::vector<double> row_snvs;
    };

    // The state of the ADMM iterations, to continue a run (Options::initial_state, Result::state). Only the start
    // of a run changes with it: the problem, its optimum and the certificate do not.
    struct WarmState {
        std::vector<double> frequencies;  // the iterate f (k entries; not the diluted f of the result); empty: none
        // the multipliers, unscaled (beta_j = rho_j lambda_j, so a state carries over to other penalties), one per row
        // of E in its order: SNV rows, then the state rows (segments in order, C_s sorted), then the penalty rows.
        // A NaN entry (or a missing one at the end) starts that row's multiplier as without a state.
        std::vector<double> multipliers;
        std::vector<double> prox;         // per SNV row, y_i / hat c_i of its last y-update (start of the next); NaN: none
    };
    constexpr double kMaxPrecision = 1e100;

    // The SNV loss of one row in the scaled variable p = y / hat c (test access): value, first and second derivative
    // (deriv 0, 1, 2), with precision s (+inf: the binomial or read-error loss), error rate e and tangent point tau.
    double snv_row_loss(double p, double v, double d, double s, double e, double tau, int deriv);
    // The y-update argmin_p L(p) + r/2 (p - w)^2 and the lower-bound term h_i(beta) (over [ylo, yhi] if tau > 0,
    // else over [0, hat c]) of a beta-binomial row (s finite).
    double snv_row_prox_bb(double r, double w, double v, double d, double s, double e, double tau);
    double snv_row_h_bb(double beta, double c, double v, double d, double s, double e, double tau, double ylo, double yhi);

    struct Options {
        double rho = 100.0;      // penalty, the same for every row of E
        // penalty of row j is kappa times the curvature of its loss; kappa < 0: kappa = 1 / sqrt(lambda_min lambda_max)
        // of Sigma0^(-1/2) E^T H E Sigma0^(-1/2) (root excluded); kappa = 0: the scalar penalty rho on every row
        double kappa = -1.0;
        double eps = 1.0;        // stop when L(u) - d(beta) <= eps (absolute, in units of the loss)
        int max_iterations = 100000;
        int check_every = 10;    // iterations between evaluations of the stopping rule
        int polish_steps = 1;    // exponentiated-gradient steps on the usages at each check (0: none)
        double alpha = 1.6;      // over-relaxation (Boyd et al. 2011, Sec. 3.4.3), in (0, 2); 1 is plain ADMM
        bool verbose = false;
        int anderson_memory = 10; // Anderson acceleration with this many past steps (0: off; SCS default 10)
        double anderson_reg = 1e-10;
        bool warm_prox = true;   // start the y-update of each SNV from its previous value
        // warm start: usages to start from (one per clone; empty: uniform). The multipliers start at
        // lambda = grad L(E f) / rho, the value they take at a fixed point with these usages.
        std::vector<double> initial_usages;
        // exact pins: every node_penalty entry with w > 0 fixes f_v = t exactly (a hard constraint; its weight
        // is ignored) instead of adding a squared-loss row. The feasible set is then a product of scaled
        // simplices, one per component of the tree cut above the pinned nodes; the f-update projects onto it
        // component by component and the lower bound minimizes over it. If the pins are infeasible (a pinned
        // node's target below the sum of its pinned descendants' next to it), or if some SNV row has an infinite
        // loss at every point that keeps them (its E_i f confined to <= 0 with variant reads, to >= hat c_i with
        // reference reads, or above hat c_i with any reads: a VAF above 1 is outside the domain of the binomial loss
        // also on a row without reference reads), run returns at once with pins_infeasible set (a row with a positive
        // error_threshold has a finite loss everywhere and never makes the pins infeasible; nor does a row of
        // Instance::quad_rows, which stays a squared-loss row). Fixed when the solver is prepared.
        bool exact_pins = false;
        // warm start from the state of an earlier run on an instance with the same tree (frequencies) and rows matched
        // entry by entry (multipliers, prox; entries may be NaN). With frequencies, they replace initial_usages as the
        // start of f; every multiplier not given starts as with initial_usages (the gradient of its row's loss at E f
        // over rho). Ignored with exact_pins.
        WarmState initial_state;
        bool return_state = false;  // fill Result::state with the state at the end of the run
    };

    struct Result {
        std::vector<double> usages;       // u^(t), the usages of the dilution (25)
        std::vector<double> frequencies;  // their frequencies
        double loss;                      // L(u^(t))
        double lower_bound;               // d(beta^(t)) (24)
        int iterations;
        int anderson_accepted, anderson_rejected;
        double kappa;                     // kappa used (0 in scalar mode)
        bool converged;
        double runtime_ms;                // of the run (solve: setup included)
        double setup_ms = 0.0;            // of the preparation (solve only)
        bool pins_infeasible = false;     // exact_pins only: the pins admit no feasible frequencies
        WarmState state;                  // with Options::return_state: the state at the end (to continue from)
    };

    /*
     * The part of solve that does not depend on the penalty targets: the event matrix, kappa, rho, the
     * damping sigma and the tree solver of the f-update. Built once from an Instance and the options
     * rho and kappa (which fix the penalties); `run` then performs the iterations. The structure of
     * instance.node_penalty (nodes and weights) is fixed here; its targets are the default targets
     * of run and may be replaced at every run; instance.quad_rows (targets included) is fixed here. A run uses
     * every other field of its Options (eps,
     * initial_usages, ...); rho and kappa of the Options passed to run are ignored.
     * A PreparedSolver is not thread-safe (run changes its scratch state); use one per thread.
     */
    class PreparedSolver {
    public:
        PreparedSolver(const Instance& instance, const Options& options);
        ~PreparedSolver();
        PreparedSolver(PreparedSolver&&) noexcept;
        PreparedSolver& operator=(PreparedSolver&&) noexcept;

        // one target per entry of instance.node_penalty (also those of weight 0), in that order
        Result run(const std::vector<double>& penalty_targets, const Options& options);
        Result run(const Options& options);  // with the targets of the instance
        double setup_ms() const;
        int num_penalty_targets() const;
    private:
        struct Impl;
        std::unique_ptr<Impl> impl;
    };

    // prepare + run
    Result solve(const Instance& instance, const Options& options);
};

#endif
