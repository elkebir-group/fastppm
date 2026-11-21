#ifndef COPY_NUMBER_ADMM_CONSENSUS_H
#define COPY_NUMBER_ADMM_CONSENSUS_H

#include <vector>

#include "Solver.h"

/*
 * Consensus ADMM over per-segment fastppm-CN solves (one sample).
 *
 * Every segment s has an Instance over its own tree; node_of[s][c] is the node of cluster c in that tree
 * (every segment contains every cluster). Each segment keeps a local copy f_c^s of the cluster
 * frequencies, with the consensus z_c and scaled duals u_c^s (Boyd et al. 2011, Sec. 7.1):
 *
 *   f^s <- argmin_{f^s feasible} l_s(f^s) + (rho/2) sum_c (f_c^s - z_c + u_c^s)^2   (solve with node_penalty)
 *   z_c <- mean_s (f_c^s + u_c^s)
 *   u_c^s <- u_c^s + f_c^s - z_c
 *
 * Stopping (Boyd Sec. 3.3.1): ||r|| <= sqrt(SK) eps_abs + eps_rel max(||f||, sqrt(S) ||z||) and
 * ||s|| = rho sqrt(S) ||z - z_prev|| <= sqrt(SK) eps_abs + eps_rel rho ||u||. The inner tolerance (absolute
 * objective gap of the segment solve) at iteration k is max(eps_floor, min(eps_init eps_decay^k,
 * eps_ratio rho S ||r_{k-1}||^2)), the cap applying from the second iteration on.
 */
namespace CopyNumberADMM {
    struct ConsensusOptions {
        double rho = 1.0;          // consensus penalty
        double eps_abs = 1e-6;
        double eps_rel = 1e-3;
        int max_iter = 500;        // outer iterations (a smaller value gives an inexact M-step)
        double eps_init = 1.0;
        double eps_decay = 0.5;
        double eps_floor = 1e-3;
        double eps_ratio = 1e-3;
        bool warm = true;          // pass the previous usages of each segment to its next solve
        int threads = 1;           // threads over segments (results do not depend on it)
        Options inner;             // options of the segment solves (eps and initial_usages are set here)
    };

    struct ConsensusProblem {
        std::vector<Instance> instances;           // per segment; node_penalty must be empty
        std::vector<std::vector<int>> node_of;     // node_of[s][c]
        // Initialization (used only when z0 is empty): unpenalized instances (e.g. with data-free nodes
        // contracted) and, per segment and cluster, the nodes of that instance whose frequencies sum to
        // f_c. If init_instances is empty, `instances` without penalty and node_of are used.
        std::vector<Instance> init_instances;
        std::vector<std::vector<std::vector<int>>> init_nodes;
        std::vector<double> z0;                    // optional warm start (K); with it u0 is used (S x K, row-major)
        std::vector<double> u0;                    // empty: zeros
        std::vector<std::vector<double>> usages0;  // optional per-segment initial usages of the first solve
    };

    struct ConsensusResult {
        int K = 0, S = 0;
        std::vector<double> z;                        // K
        std::vector<double> f_local, u;               // S x K, row-major
        std::vector<std::vector<double>> usages, frequencies;  // per segment, over the instance's nodes
        std::vector<double> primal, dual, eps_pri, eps_dual, eps;  // history, one entry per iteration
        int iterations = 0;
        int calls = 0;                                // segment solves, initialization included
        long long inner_iterations = 0;
        bool converged = false;
        double runtime_ms = 0.0;
        double setup_ms = 0.0;                        // wall time of preparing the segment solvers of the penalized loop
        double run_ms = 0.0;                          // summed run time of the penalized segment solves (over threads)
    };

    ConsensusResult solve_consensus(const ConsensusProblem& problem, const ConsensusOptions& options);
}

#endif
