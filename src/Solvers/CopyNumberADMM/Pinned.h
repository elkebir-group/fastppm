#ifndef COPY_NUMBER_ADMM_PINNED_H
#define COPY_NUMBER_ADMM_PINNED_H

#include "Solver.h"

#include <vector>

/*
 * Batched pinned solves: many independent fastppm-CN problems, one per (segment tree, sample), each with the
 * frequencies of chosen nodes (the clusters) pulled to shared targets by a heavy squared penalty.
 *
 * A PinnedTree holds one segment under one segment tree for all P samples. For sample p the solved instance is
 * built as follows (this mirrors decifercn.build.segment_instance and expand_frequencies, so the instance is the
 * same one and the result is bit-identical to a regress_copy_number call per sample):
 *   - rows r with total[r, p] > 0 and a positive row_weight are kept, with their row_weight (a row of weight 0 is the
 *     row with the reads 0, 0, as in regress_copy_number, and a row without reads is dropped here; a dropped row
 *     loses its domain 0 <= y <= hat c, which regress_copy_number keeps for a row of weight 0 or total 0);
 *   - node x is used if a kept row has m(x) != m(parent(x)) (the root: m(0) != 0), if its state differs from its
 *     parent's, if it is the root, or if it is a pinned node (when pin_weight > 0); unused nodes are contracted
 *     (their children attach to the nearest used ancestor), the kept nodes keep their order;
 *   - one segment (all rows in segment 0) with state fractions mu[., p], mean copy number chat[p], weight w;
 *   - the quad rows j with quad_weight[j, p] > 0, as Instance::quad_rows (m over the kept nodes, quad_target[j, p],
 *     quad_weight[j, p]); they mark used nodes like the kept SNV rows;
 *   - node_penalty (pinned node c, target[c, p], pin_weight) for c = 0..K-1, in that order.
 * The frequency of a contracted node is the sum of its children's (children in increasing order).
 */
namespace CopyNumberADMM {
    struct PinnedTree {
        int k = 0, n = 0;
        std::vector<int> parent;           // k, parent[0] = -1
        std::vector<State> states;         // k
        std::vector<int> multiplicity;     // n x k, row-major
        std::vector<double> variant;       // n x P, row-major
        std::vector<double> total;         // n x P, row-major
        std::vector<State> mu_states;      // the listed states of the state fractions, in order
        std::vector<double> mu;            // mu_states.size() x P, row-major
        std::vector<double> mean_copy_number;  // P
        double weight = 1.0;               // w of the squared loss on the state fractions
        std::vector<int> pin_nodes;        // K tree nodes
        double error_rate = 0.0;           // Instance::error_rate of every SNV row (0: the binomial loss)
        // Instance::precision of every SNV row of sample p: empty (+inf, the binomial or read-error loss), one value
        // for every sample, or P values (one per sample); +inf entries keep the loss of that sample
        std::vector<double> precision;
        // Instance::row_weight: empty (1 on every row), one value for every row, or n values (one per row, the same
        // in every sample); a row of weight 0 has the reads 0, 0 and is dropped like a row with total 0. A dropped row
        // (weight 0 or total 0) loses its domain here (0 <= y <= hat c with tangent point 0 no longer constrains the
        // frequencies), while regress_copy_number keeps the domain of such a row
        std::vector<double> row_weight;
        // Instance::quad_rows: nq rows with per-node values quad_multiplicity (nq x k, row-major), targets quad_target
        // and weights quad_weight (nq x P each, row-major; weights finite and >= 0). In sample p a row of positive
        // weight is kept (after the SNV rows' segment, in order) and marks its nodes as used as an SNV row does (m(x) !=
        // m(parent(x)), the root: m(0) != 0); a row of weight 0 in p is dropped (as regress_copy_number drops it).
        int nq = 0;
        std::vector<double> quad_multiplicity, quad_target, quad_weight;
    };

    struct PinnedResult {
        // per tree, k x P row-major: frequencies over all nodes, usages (0 on contracted nodes)
        std::vector<std::vector<double>> frequencies, usages;
        std::vector<double> loss;          // T x P
        std::vector<int> iterations;       // T x P
        std::vector<int> converged;        // T x P
        std::vector<int> kept;             // T x P, number of nodes passed to the solver
        std::vector<int> fallback;         // T x P, exact pins only: 0 exact solve kept; solved with the penalty
                                           // instead: 1 exact run not converged, 2 pins infeasible (pins_infeasible)
        std::vector<double> exact_loss, exact_lower_bound;  // T x P, exact pins only: of the exact run
        std::vector<int> exact_iterations;                  // T x P, exact pins only: of the exact run
        double run_ms = 0.0;               // wall of the whole batch
        double solve_ms = 0.0;             // sum of the per-solve runtimes (setup included)
    };

    // targets: K x P row-major. initial_usages: empty, or one k x P vector per tree (an empty vector or one with
    // a zero column for a sample means no warm start there); entries on contracted nodes are ignored.
    PinnedResult solve_pinned(const std::vector<PinnedTree>& trees, int P, const std::vector<double>& targets,
                              double pin_weight, const Options& options, int threads,
                              const std::vector<std::vector<double>>& initial_usages,
                              bool exact_pins = false, int exact_max_iterations = 5000);
    // exact_pins: solve each problem with the pins as hard constraints (Options::exact_pins; pin_weight > 0 is
    // then only the flag that pins exist); if the pins are infeasible or the solve does not converge within
    // exact_max_iterations, that problem is solved with the penalty as without exact_pins (fallback 2 if the exact run
    // reported pins_infeasible, 1 if it did not converge).
}

#endif
