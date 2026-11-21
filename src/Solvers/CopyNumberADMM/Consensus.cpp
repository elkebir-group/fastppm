#include "Consensus.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace CopyNumberADMM {
namespace {
    // Runs body(s) for s in [0, S) on `threads` threads; an exception of any task is rethrown afterwards.
    template <class F>
    void parallel_segments(int S, int threads, F body) {
        std::exception_ptr err;
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads)) if (threads > 1)
#endif
        for (int s = 0; s < S; ++s) {
            try {
                body(s);
            } catch (...) {
#ifdef _OPENMP
                #pragma omp critical(consensus_error)
#endif
                { if (!err) err = std::current_exception(); }
            }
        }
        if (err) std::rethrow_exception(err);
    }

    double norm(const std::vector<double>& x) {
        double s = 0.0;
        for (double v : x) s += v * v;
        return std::sqrt(s);
    }
}

ConsensusResult solve_consensus(const ConsensusProblem& pb, const ConsensusOptions& opt) {
    auto start = std::chrono::high_resolution_clock::now();
    const int S = static_cast<int>(pb.instances.size());
    if (S == 0) throw std::invalid_argument("no segments");
    if (static_cast<int>(pb.node_of.size()) != S) throw std::invalid_argument("node_of must have one entry per segment");
    const int K = static_cast<int>(pb.node_of[0].size());
    for (int s = 0; s < S; ++s) {
        if (static_cast<int>(pb.node_of[s].size()) != K) throw std::invalid_argument("every segment must have every cluster");
        if (!pb.instances[s].node_penalty.empty()) throw std::invalid_argument("instances must not carry a node_penalty");
        const int k = static_cast<int>(pb.instances[s].parent.size());
        for (int x : pb.node_of[s]) if (x < 0 || x >= k) throw std::invalid_argument("node_of out of range");
    }
    if (!(opt.rho > 0.0)) throw std::invalid_argument("rho must be positive");
    const bool cold = pb.z0.empty();
    if (!cold && static_cast<int>(pb.z0.size()) != K) throw std::invalid_argument("z0 must have one entry per cluster");
    if (!pb.u0.empty() && static_cast<int>(pb.u0.size()) != S * K) throw std::invalid_argument("u0 must have S x K entries");
    if (!pb.usages0.empty() && static_cast<int>(pb.usages0.size()) != S) throw std::invalid_argument("usages0 must have one entry per segment");

    ConsensusResult res;
    res.K = K;
    res.S = S;
    std::vector<double> fl(static_cast<size_t>(S) * K, 0.0), z(K, 0.0), u(static_cast<size_t>(S) * K, 0.0);
    std::vector<std::vector<double>> usages(S), freqs(S);
    std::vector<int> seg_iters(S, 0);
    auto at = [K](int s, int c) { return static_cast<size_t>(s) * K + c; };

    // initialization: unpenalized segment solves, z = their average over segments
    if (cold) {
        const bool own_init = !pb.init_instances.empty();
        const std::vector<Instance>& init = own_init ? pb.init_instances : pb.instances;
        if (static_cast<int>(init.size()) != S) throw std::invalid_argument("init_instances must have one entry per segment");
        if (own_init && static_cast<int>(pb.init_nodes.size()) != S) throw std::invalid_argument("init_nodes must have one entry per segment");
        parallel_segments(S, opt.threads, [&](int s) {
            Options o = opt.inner;
            o.eps = opt.eps_init;
            o.initial_usages.clear();
            Result r = solve(init[s], o);
            seg_iters[s] = r.iterations;
            for (int c = 0; c < K; ++c) {
                if (own_init) {
                    double sum = 0.0;
                    for (int x : pb.init_nodes[s][c]) sum += r.frequencies[x];
                    fl[at(s, c)] = sum;
                } else {
                    fl[at(s, c)] = r.frequencies[pb.node_of[s][c]];
                }
            }
        });
        res.calls += S;
        for (int s = 0; s < S; ++s) res.inner_iterations += seg_iters[s];
        for (int c = 0; c < K; ++c) {
            double sum = 0.0;
            for (int s = 0; s < S; ++s) sum += fl[at(s, c)];
            z[c] = sum / S;
        }
    } else {
        z = pb.z0;
        if (!pb.u0.empty()) u = pb.u0;
    }
    if (!pb.usages0.empty()) usages = pb.usages0;

    const double rho = opt.rho;
    double rnorm = 0.0;
    bool ok = false;
    int k = 0;
    std::vector<double> zprev(K), flz(static_cast<size_t>(S) * K);
    // One prepared solver per segment for the penalized instance: the weights rho/2 are fixed (as is rho), so
    // only the targets z_c - u_c^s change between outer iterations.
    std::vector<std::unique_ptr<PreparedSolver>> prepared(S);
    std::vector<double> seg_ms(S, 0.0);
    if (opt.max_iter > 0) {
        auto t_setup = std::chrono::high_resolution_clock::now();
        parallel_segments(S, opt.threads, [&](int s) {
            Instance inst = pb.instances[s];
            inst.node_penalty.reserve(K);
            for (int c = 0; c < K; ++c) inst.node_penalty.emplace_back(pb.node_of[s][c], 0.0, rho / 2.0);
            prepared[s] = std::make_unique<PreparedSolver>(inst, opt.inner);
        });
        res.setup_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - t_setup).count();
    }
    for (; k < opt.max_iter; ++k) {
        double eps = std::max(opt.eps_floor, opt.eps_init * std::pow(opt.eps_decay, k));
        if (k > 0) eps = std::max(opt.eps_floor, std::min(eps, opt.eps_ratio * rho * S * rnorm * rnorm));
        parallel_segments(S, opt.threads, [&](int s) {
            std::vector<double> targets(K);
            for (int c = 0; c < K; ++c) targets[c] = z[c] - u[at(s, c)];
            Options o = opt.inner;
            o.eps = eps;
            o.initial_usages.clear();
            if (opt.warm && !usages[s].empty()) o.initial_usages = usages[s];
            Result r = prepared[s]->run(targets, o);
            seg_iters[s] = r.iterations;
            seg_ms[s] += r.runtime_ms;
            usages[s] = r.usages;
            freqs[s] = r.frequencies;
            for (int c = 0; c < K; ++c) fl[at(s, c)] = r.frequencies[pb.node_of[s][c]];
        });
        res.calls += S;
        for (int s = 0; s < S; ++s) res.inner_iterations += seg_iters[s];
        zprev = z;
        for (int c = 0; c < K; ++c) {
            double sum = 0.0;
            for (int s = 0; s < S; ++s) sum += fl[at(s, c)] + u[at(s, c)];
            z[c] = sum / S;
        }
        for (int s = 0; s < S; ++s)
            for (int c = 0; c < K; ++c) u[at(s, c)] += fl[at(s, c)] - z[c];
        double r2 = 0.0;
        for (int s = 0; s < S; ++s)
            for (int c = 0; c < K; ++c) { double d = fl[at(s, c)] - z[c]; r2 += d * d; }
        rnorm = std::sqrt(r2);
        std::vector<double> dz(K);
        for (int c = 0; c < K; ++c) dz[c] = z[c] - zprev[c];
        double snorm = rho * std::sqrt(static_cast<double>(S)) * norm(dz);
        double e_pri = std::sqrt(static_cast<double>(S) * K) * opt.eps_abs +
                       opt.eps_rel * std::max(norm(fl), norm(z) * std::sqrt(static_cast<double>(S)));
        double e_dual = std::sqrt(static_cast<double>(S) * K) * opt.eps_abs + opt.eps_rel * rho * norm(u);
        res.primal.push_back(rnorm);
        res.dual.push_back(snorm);
        res.eps_pri.push_back(e_pri);
        res.eps_dual.push_back(e_dual);
        res.eps.push_back(eps);
        if (rnorm <= e_pri && snorm <= e_dual) { ok = true; ++k; break; }
    }
    res.iterations = k;
    for (double x : seg_ms) res.run_ms += x;
    res.converged = ok;
    res.z = z;
    res.f_local = fl;
    res.u = u;
    res.usages = usages;
    res.frequencies = freqs;
    res.runtime_ms = std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start).count();
    return res;
}
}
