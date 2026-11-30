#include <algorithm>
#include <cmath>
#include <limits>

#include "Solver.h"
#include "PiecewiseQuadraticF.h"
#include "../TreeStructuredDualDP.h"

namespace L2Solver {
    template <typename T>
    void BasicSolver<T>::initialize() {
        postorder = clone_tree.postorder_traversal(vertex_map[root]);
        preorder = clone_tree.preorder_traversal(vertex_map[root]);
        num_descendants = std::vector(clone_tree.size(), 1);
        for (auto u : postorder) {
            if (clone_tree.out_degree(u) == 0) continue;

            const auto& children = clone_tree.successors(u);
            for (auto v : children) {
                num_descendants[u] += num_descendants[v];
            }
        }

        for (size_t i = 0; i < clone_tree.size(); ++i) {
            fs.push_back(PiecewiseQuadraticF<T>(num_descendants[i] + 1));
            gs.push_back(PiecewiseQuadraticF<T>(num_descendants[i] + 1));
        }

        cs.reserve(clone_tree.size() + 1);
    }

    template <typename T>
    void BasicSolver<T>::solve() {
        size_t nrows = frequency_matrix.size();

        T obj = 0;
        for (size_t j = 0; j < nrows; ++j) {
            forward_solve<PiecewiseQuadraticF<T>, T>(clone_tree, postorder, vertex_map, frequency_matrix, weight_matrix, root, fs, gs, cs, j);
            if (fix_root_frequency) {
                obj += solve_fixed_root(j);
                continue;
            }
            const PiecewiseQuadraticF<T>& f = fs[vertex_map[root]];
            f.get_derivative_intercepts(cs);

            T alpha_0 = 0.0;
            size_t i = 0;
            for (i = 0; i < cs.size();) {
                if (cs[i] - 1 <= 0) break;
                i++;
            }

            if (i == 0) {
                alpha_0 = (1.0 - f.c0) / f.m0;
            } else {
                alpha_0 = (1.0 - cs[i - 1]) / f.slopes[i - 1] + f.breakpoints[i - 1];
            }

            // f_root <= 1: its multiplier alpha_0 is nonnegative (f_root = 1 is handled by solve_fixed_root)
            alpha_0 = std::max(T(0), alpha_0);
            obj += f(alpha_0, cs) - alpha_0;
            backtrack(alpha_0, j);
        }

        this->objective = obj;
    }

    /*
     * Fixed root frequency (f_root = 1): the root is not a variable, so its target and weight do not affect the
     * frequencies; they only add the constant w_root (1 - fhat_root)^2 to the returned objective. The problem
     * is the one of the subtrees of the root's children under the single constraint that their frequencies
     * sum to at most 1. Its multiplier alpha >= 0 maximizes G(alpha) - alpha, where G = gs[root]
     * is the sum of the children's dual functions and G'(alpha) (nonincreasing, piecewise linear, 0 for large
     * alpha) is the sum of the children's frequencies given alpha: alpha = 0 if G'(0) <= 1, else G'(alpha) = 1.
     *
     * Solving through the root's own dual function instead (f_root = F'(alpha_0) = 1, as in the free-root
     * case) divides by the root's weight: F' has slope -1 / (2 w_root) away from its kinks, so when w_root is
     * small next to the weights below it (in fastppm-CN, the damping of a root that only a lightly weighted
     * row touches) alpha_0 and the root's multiplier lose every digit, and the children's frequencies come
     * back summing to more than 1.
     */
    template <typename T>
    T BasicSolver<T>::solve_fixed_root(int j) {
        const int r = vertex_map[root];
        T alpha = 0;
        if (clone_tree.out_degree(r) > 0) {
            const PiecewiseQuadraticF<T>& g = gs[r];
            g.get_derivative_intercepts(cs);
            const size_t nb = g.breakpoints.size();
            size_t p0 = 0;  // piece of 0: the number of breakpoints <= 0
            while (p0 < nb && g.breakpoints[p0] <= 0) ++p0;
            if (g.derivative(0, p0, cs) > 1) {
                // the first piece p >= p0 whose right end (b_p, or +inf) has G' <= 1; G' = 1 inside it
                size_t p = p0;
                while (p < nb && cs[p] > 1) ++p;
                const T lo = p == 0 ? T(0) : std::max(T(0), g.breakpoints[p - 1]);
                if (p == nb && nb > 0) {
                    // Past the last breakpoint every child's frequency is 0, so G' = 0 there exactly and the
                    // crossing G' = 1 lies at or before it: G' > 1 at the last breakpoint is rounding in the
                    // accumulated intercepts. Extrapolating the last piece would give a huge or infinite alpha,
                    // at which the backtrack's (alpha_c - gamma) cancels and the children come back at their
                    // targets. The last breakpoint is the smallest alpha at which every child is at 0 in exact
                    // arithmetic, so it keeps the sum condition (at the cost of optimality, already lost).
                    alpha = lo;
                } else {
                    const T m = g.slope(p);
                    const T hi = p < nb ? g.breakpoints[p] : std::numeric_limits<T>::infinity();
                    if (m < 0) {
                        alpha = p == 0 ? (1 - g.c0) / m : g.breakpoints[p - 1] + (1 - cs[p - 1]) / m;
                    } else {
                        alpha = hi;  // no decrease inside the piece: only its right end can reach 1
                    }
                    alpha = std::min(std::max(alpha, lo), hi);
                    if (!std::isfinite(alpha)) alpha = lo;
                }
            }
        }
        alphas[j][r] = alpha;
        frequencies[j][root] = 1;
        T obj = weight_matrix[j][root] * (1 - frequency_matrix[j][root]) * (1 - frequency_matrix[j][root]);
        backtrack(alpha, j, true);
        for (size_t v = 0; v < frequency_matrix[j].size(); ++v) {
            if (static_cast<int>(v) == root) continue;
            const T dv = frequencies[j][v] - frequency_matrix[j][v];
            obj += weight_matrix[j][v] * dv * dv;
        }
        return obj;
    }

    template <typename T>
    void BasicSolver<T>::backtrack(T alpha_0, int j, bool root_done) {
      for (auto u : preorder) {
            int i = clone_tree[u].data;
            if (root_done && i == root) continue;  // alphas[j][root] and the root frequency are set

            const auto& children = clone_tree.successors(u);

            const PiecewiseQuadraticF<T>& g = gs[u];

            T gamma;
            if (i == root) {
                gamma = alpha_0;
            } else {
                int p = clone_tree.predecessors(u)[0]; // convert i to vertex coordinates, then get the parent
                gamma = alphas[j][p]; // get the parent's alpha
            }

            T freq = frequency_matrix[j][i];
            T weight = weight_matrix[j][i];

            T alpha;
            if (children.size() == 0) {
                alpha = std::max(T(0), gamma - T(2) * weight * freq);
            } else {
                alpha = g.compute_argmin(gamma, freq, weight, cs);
            }

            alphas[j][u] = alpha;
            frequencies[j][i] = (alpha - gamma) / (2.0 * weight) + freq;
        }
    }

    template class BasicSolver<float>;
    template class BasicSolver<double>;
};
