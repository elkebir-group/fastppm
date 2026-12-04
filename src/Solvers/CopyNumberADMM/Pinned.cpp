#include "Pinned.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <tuple>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace CopyNumberADMM {
namespace {
    struct Built {
        Instance instance;
        std::vector<int> kept;   // tree nodes passed to the solver, increasing
        std::vector<char> used;  // k
    };

    Built build(const PinnedTree& t, int P, int p, const std::vector<double>& targets, double pin_weight) {
        const int k = t.k, n = t.n;
        Built b;
        b.used.assign(k, 0);
        std::vector<int> rows;
        auto weight = [&](int r) { return t.row_weight.empty() ? 1.0 : t.row_weight[t.row_weight.size() == 1 ? 0 : r]; };
        for (int r = 0; r < n; ++r)
            if (t.total[static_cast<size_t>(r) * P + p] > 0 && weight(r) > 0.0) rows.push_back(r);  // weight 0: reads 0, 0
        for (int r : rows) {
            const int* m = t.multiplicity.data() + static_cast<size_t>(r) * k;
            if (m[0] != 0) b.used[0] = 1;
            for (int x = 1; x < k; ++x)
                if (m[x] != m[t.parent[x]]) b.used[x] = 1;
        }
        std::vector<int> qrows;  // quad rows of positive weight in sample p (weight 0: loss 0, dropped)
        for (int j = 0; j < t.nq; ++j)
            if (t.quad_weight[static_cast<size_t>(j) * P + p] > 0.0) qrows.push_back(j);
        for (int j : qrows) {
            const double* m = t.quad_multiplicity.data() + static_cast<size_t>(j) * k;
            if (m[0] != 0.0) b.used[0] = 1;
            for (int x = 1; x < k; ++x)
                if (m[x] != m[t.parent[x]]) b.used[x] = 1;
        }
        b.used[0] = 1;
        for (int x = 1; x < k; ++x)
            if (t.states[x] != t.states[t.parent[x]]) b.used[x] = 1;
        if (pin_weight > 0)
            for (int x : t.pin_nodes) b.used[x] = 1;
        std::vector<int> pos(k, -1);
        for (int x = 0; x < k; ++x)
            if (b.used[x]) { pos[x] = static_cast<int>(b.kept.size()); b.kept.push_back(x); }
        const int kk = static_cast<int>(b.kept.size());
        Instance& in = b.instance;
        in.parent.assign(kk, -1);
        for (int j = 1; j < kk; ++j) {
            int y = t.parent[b.kept[j]];
            while (!b.used[y]) y = t.parent[y];
            in.parent[j] = pos[y];
        }
        in.states.assign(1, std::vector<State>(kk));
        for (int j = 0; j < kk; ++j) in.states[0][j] = t.states[b.kept[j]];
        in.multiplicity.resize(rows.size());
        in.segment.assign(rows.size(), 0);
        in.variant.resize(rows.size());
        in.total.resize(rows.size());
        for (size_t i = 0; i < rows.size(); ++i) {
            const int r = rows[i];
            const int* m = t.multiplicity.data() + static_cast<size_t>(r) * k;
            in.multiplicity[i].resize(kk);
            for (int j = 0; j < kk; ++j) in.multiplicity[i][j] = m[b.kept[j]];
            in.variant[i] = t.variant[static_cast<size_t>(r) * P + p];
            in.total[i] = t.total[static_cast<size_t>(r) * P + p];
        }
        in.state_fractions.assign(1, {});
        for (size_t s = 0; s < t.mu_states.size(); ++s)
            in.state_fractions[0].emplace_back(t.mu_states[s].first, t.mu_states[s].second, t.mu[s * P + p]);
        in.mean_copy_number = {t.mean_copy_number[p]};
        in.segment_weight = {t.weight};
        if (!t.row_weight.empty()) {
            in.row_weight.resize(rows.size());
            for (size_t i = 0; i < rows.size(); ++i) in.row_weight[i] = weight(rows[i]);
        }
        if (t.error_rate > 0.0) in.error_rate = {t.error_rate};
        if (!t.precision.empty()) {
            const double s = t.precision[t.precision.size() == 1 ? 0 : p];
            if (std::isfinite(s)) in.precision = {s};
        }
        for (int j : qrows) {
            const double* m = t.quad_multiplicity.data() + static_cast<size_t>(j) * k;
            Instance::QuadRow q;
            q.m.resize(kk);
            for (int i = 0; i < kk; ++i) q.m[i] = m[b.kept[i]];
            q.target = t.quad_target[static_cast<size_t>(j) * P + p];
            q.weight = t.quad_weight[static_cast<size_t>(j) * P + p];
            in.quad_rows.push_back(std::move(q));
        }
        if (pin_weight > 0)
            for (size_t c = 0; c < t.pin_nodes.size(); ++c)
                in.node_penalty.emplace_back(pos[t.pin_nodes[c]], targets[c * P + p], pin_weight);
        return b;
    }

    void check(const PinnedTree& t, int P, size_t K) {
        const int k = t.k, n = t.n;
        if (k < 1 || static_cast<int>(t.parent.size()) != k || static_cast<int>(t.states.size()) != k)
            throw std::invalid_argument("pinned tree: parent and states must have k entries");
        if (t.parent[0] != -1) throw std::invalid_argument("pinned tree: node 0 must be the root");
        for (int x = 1; x < k; ++x)
            if (t.parent[x] < 0 || t.parent[x] >= x) throw std::invalid_argument("pinned tree: parent[x] must be in [0, x)");
        if (t.multiplicity.size() != static_cast<size_t>(n) * k) throw std::invalid_argument("pinned tree: multiplicity must be n x k");
        if (t.variant.size() != static_cast<size_t>(n) * P || t.total.size() != static_cast<size_t>(n) * P)
            throw std::invalid_argument("pinned tree: variant and total must be n x P");
        for (size_t i = 0; i < t.variant.size(); ++i)
            if (!(t.variant[i] >= 0.0 && t.variant[i] <= t.total[i]) || !std::isfinite(t.total[i]))
                throw std::invalid_argument("reads must satisfy 0 <= variant <= total (finite)");
        if (t.mu.size() != t.mu_states.size() * P) throw std::invalid_argument("pinned tree: mu must be (states) x P");
        if (static_cast<int>(t.mean_copy_number.size()) != P) throw std::invalid_argument("pinned tree: mean_copy_number must have P entries");
        if (t.pin_nodes.size() != K) throw std::invalid_argument("pinned tree: pin_nodes must have K entries");
        for (int x : t.pin_nodes)
            if (x < 0 || x >= k) throw std::invalid_argument("pinned tree: pin node out of range");
        if (!(t.error_rate >= 0.0 && t.error_rate < 0.5)) throw std::invalid_argument("pinned tree: error_rate must be in [0, 1/2)");
        if (!t.precision.empty() && t.precision.size() != 1 && static_cast<int>(t.precision.size()) != P)
            throw std::invalid_argument("pinned tree: precision must have one entry or one per sample");
        for (double s : t.precision)
            if (!(s > 0.0)) throw std::invalid_argument("pinned tree: precision must be positive (+inf: the binomial loss)");
        if (!t.row_weight.empty() && t.row_weight.size() != 1 && static_cast<int>(t.row_weight.size()) != n)
            throw std::invalid_argument("pinned tree: row_weight must have one entry or one per row");
        for (double w : t.row_weight)
            if (!(w >= 0.0) || !std::isfinite(w)) throw std::invalid_argument("pinned tree: row_weight must be finite and nonnegative");
        if (t.nq < 0 || t.quad_multiplicity.size() != static_cast<size_t>(t.nq) * k ||
            t.quad_target.size() != static_cast<size_t>(t.nq) * P || t.quad_weight.size() != static_cast<size_t>(t.nq) * P)
            throw std::invalid_argument("pinned tree: quad_multiplicity must be nq x k, quad_target and quad_weight nq x P");
        for (size_t i = 0; i < t.quad_weight.size(); ++i)
            if (!(t.quad_weight[i] >= 0.0) || !std::isfinite(t.quad_weight[i]) || !std::isfinite(t.quad_target[i]))
                throw std::invalid_argument("pinned tree: quad_weight must be finite and nonnegative, quad_target finite");
        for (double x : t.quad_multiplicity)
            if (!std::isfinite(x)) throw std::invalid_argument("pinned tree: quad_multiplicity must be finite");
    }
}

PinnedResult solve_pinned(const std::vector<PinnedTree>& trees, int P, const std::vector<double>& targets,
                          double pin_weight, const Options& options, int threads,
                          const std::vector<std::vector<double>>& initial_usages,
                          bool exact_pins, int exact_max_iterations) {
    auto start = std::chrono::high_resolution_clock::now();
    const int T = static_cast<int>(trees.size());
    if (P < 1) throw std::invalid_argument("P must be positive");
    if (targets.size() % P) throw std::invalid_argument("targets must be K x P");
    const size_t K = targets.size() / P;
    for (const auto& t : trees) check(t, P, K);
    if (!initial_usages.empty() && static_cast<int>(initial_usages.size()) != T)
        throw std::invalid_argument("initial_usages must have one entry per tree");
    PinnedResult res;
    res.frequencies.resize(T);
    res.usages.resize(T);
    for (int i = 0; i < T; ++i) {
        res.frequencies[i].assign(static_cast<size_t>(trees[i].k) * P, 0.0);
        res.usages[i].assign(static_cast<size_t>(trees[i].k) * P, 0.0);
    }
    const size_t TP = static_cast<size_t>(T) * P;
    res.loss.assign(TP, 0.0);
    res.iterations.assign(TP, 0);
    res.converged.assign(TP, 0);
    res.kept.assign(TP, 0);
    res.fallback.assign(TP, 0);
    res.exact_loss.assign(TP, 0.0);
    res.exact_lower_bound.assign(TP, 0.0);
    res.exact_iterations.assign(TP, 0);
    std::vector<double> ms(TP, 0.0);
    std::exception_ptr err;
    const long long N = static_cast<long long>(TP);
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 4) num_threads(std::max(1, threads)) if (threads > 1)
#endif
    for (long long q = 0; q < N; ++q) {
        try {
            const int i = static_cast<int>(q / P), p = static_cast<int>(q % P);
            const PinnedTree& t = trees[i];
            Built b = build(t, P, p, targets, pin_weight);
            Options opt = options;
            opt.initial_usages.clear();
            if (!initial_usages.empty() && initial_usages[i].size() == static_cast<size_t>(t.k) * P) {
                std::vector<double> u0(b.kept.size());
                double s = 0.0;
                for (size_t j = 0; j < b.kept.size(); ++j) s += (u0[j] = initial_usages[i][static_cast<size_t>(b.kept[j]) * P + p]);
                if (s > 0) opt.initial_usages = std::move(u0);
            }
            Result r;
            bool done = false;
            if (exact_pins && pin_weight > 0) {
                Options ex = opt;
                ex.exact_pins = true;
                ex.max_iterations = std::min(opt.max_iterations, exact_max_iterations);
                r = solve(b.instance, ex);
                done = !r.pins_infeasible && r.converged;
                if (!done) res.fallback[q] = r.pins_infeasible ? 2 : 1;
                res.exact_loss[q] = r.loss;
                res.exact_lower_bound[q] = r.lower_bound;
                res.exact_iterations[q] = r.iterations;
                ms[q] += r.runtime_ms;
            }
            if (!done) r = solve(b.instance, opt);
            std::vector<double>& F = res.frequencies[i];
            std::vector<double>& U = res.usages[i];
            for (size_t j = 0; j < b.kept.size(); ++j) {
                F[static_cast<size_t>(b.kept[j]) * P + p] = r.frequencies[j];
                U[static_cast<size_t>(b.kept[j]) * P + p] = r.usages[j];
            }
            // contracted nodes: the sum of their children's frequencies (children in increasing order; a
            // contracted node is never the root, so its children all come after it)
            for (int x = t.k - 1; x >= 0; --x) {
                if (b.used[x]) continue;
                double sum = 0.0;
                for (int y = x + 1; y < t.k; ++y)
                    if (t.parent[y] == x) sum += F[static_cast<size_t>(y) * P + p];
                F[static_cast<size_t>(x) * P + p] = sum;
            }
            res.loss[q] = r.loss;
            res.iterations[q] = r.iterations;
            res.converged[q] = r.converged ? 1 : 0;
            res.kept[q] = static_cast<int>(b.kept.size());
            ms[q] += r.runtime_ms;
        } catch (...) {
#ifdef _OPENMP
            #pragma omp critical(pinned_error)
#endif
            { if (!err) err = std::current_exception(); }
        }
    }
    if (err) std::rethrow_exception(err);
    for (double x : ms) res.solve_ms += x;
    res.run_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start).count();
    return res;
}
}
