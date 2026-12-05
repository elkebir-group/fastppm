#include "Lib.h"
#include "DiGraph.h"
#include "CloneTree.h"
#include "Solvers/L2/Solver.h"
#include "Solvers/CopyNumberADMM/Solver.h"
#include "Solvers/CopyNumberADMM/Consensus.h"
#include "Solvers/CopyNumberADMM/Pinned.h"
#include "Solvers/PiecewiseLinear/Func.h"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>

namespace py = pybind11;

py::dict regress_frequencies(
    const std::vector<std::vector<int>>& adjacency_list,
    const std::vector<std::vector<float>> &frequency_matrix, 
    const std::optional<std::vector<std::vector<float>>>& weight_matrix,
    const std::string loss_function
) {
    std::vector<int> vertex_map(adjacency_list.size());
    digraph<int> clone_tree;
    for (size_t i = 0; i < adjacency_list.size(); i++) {
        vertex_map[i] = clone_tree.add_vertex(i);
    }

    for (size_t p = 0; p < adjacency_list.size(); p++) {
        for (size_t j = 0; j < adjacency_list[p].size(); j++) {
            size_t c = adjacency_list[p][j];
            clone_tree.add_edge(vertex_map[p], vertex_map[c]);
        }
    }

    int root_value;
    bool seen_root = false;
    for (auto n : clone_tree.nodes()) {
        if (clone_tree.in_degree(n) == 0) {
            root_value = clone_tree[n].data;
            seen_root = true;
            break;
        }
    }

    if (!seen_root) {
        throw std::invalid_argument("no root node found in the adjacency list");
    }

    std::vector<std::vector<float>> weight_matrix_value(frequency_matrix.size(), std::vector<float>(frequency_matrix[0].size(), 1.0));
    if (weight_matrix.has_value()) {
        weight_matrix_value = weight_matrix.value();
    }

    SolverResult r;
    if (loss_function == "l2") {
        L2Solver::Solver solver(clone_tree, vertex_map, frequency_matrix, weight_matrix_value, root_value);
        solver.initialize();
        solver.solve();
        auto usage_matrix = left_inverse(clone_tree, vertex_map, solver.frequencies);
        r = {-1.0, solver.objective, usage_matrix, solver.frequencies};
    } else {
        throw std::invalid_argument("loss_function must be one of ['l2']");
    }

    py::dict result;
    result["objective"] = r.objective;
    if (r.usage_matrix.has_value()) {
        result["usage_matrix"] = r.usage_matrix.value();
    }

    if (r.frequency_matrix.has_value()) {
        result["frequency_matrix"] = r.frequency_matrix.value();
    }

    return result;
}

py::list regress_read_counts_multiple_trees(
        const std::vector<std::vector<std::vector<int>>>& adjacency_lists,
        const std::vector<std::vector<int>> &variant_matrix,
        const std::vector<std::vector<int>> &total_matrix,
        const std::optional<std::vector<std::vector<float>>>& weight_matrix,
        const std::string loss_function,
        int nr_segments,
        float precision
) {
    if (variant_matrix.size() != total_matrix.size()) {
        throw std::invalid_argument("variant_matrix and total_matrix must have the same number of rows");
    }

    if (variant_matrix.size() == 0) {
        throw std::invalid_argument("variant_matrix and total_matrix must be non-empty");
    }

    if (variant_matrix[0].size() != total_matrix[0].size()) {
        throw std::invalid_argument("variant_matrix and total_matrix must have the same number of columns");
    }

    // Initialize result list
    py::list result;

    // Iterate over each tree in the list
    for (const auto& adjacency_list : adjacency_lists) {
        std::vector<int> vertex_map(adjacency_list.size());
        digraph<int> clone_tree;
        for (size_t i = 0; i < adjacency_list.size(); i++) {
            vertex_map[i] = clone_tree.add_vertex(i);
        }

        for (size_t p = 0; p < adjacency_list.size(); p++) {
            for (size_t j = 0; j < adjacency_list[p].size(); j++) {
                size_t c = adjacency_list[p][j];
                clone_tree.add_edge(vertex_map[p], vertex_map[c]);
            }
        }

        int root_value;
        bool seen_root = false;
        for (auto n: clone_tree.nodes()) {
            if (clone_tree.in_degree(n) == 0) {
                root_value = clone_tree[n].data;
                seen_root = true;
                break;
            }
        }

        if (!seen_root) {
            throw std::invalid_argument("no root node found in the adjacency list");
        }

        std::vector<std::vector<float>> weight_matrix_value(variant_matrix.size(),
                                                            std::vector<float>(variant_matrix[0].size(), 1.0));
        if (weight_matrix.has_value()) {
            weight_matrix_value = weight_matrix.value();
        }

        SolverResult r;
        if (loss_function == "l2") {
            r = l2_solve(vertex_map, variant_matrix, total_matrix, weight_matrix_value, clone_tree, root_value);
        } else if (loss_function == "binomial") {
            r = log_binomial_admm_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value);
        } else if (loss_function == "binomial_pla") {
            r = log_binomial_fixed_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value, nr_segments);
        } else if (loss_function == "binomial_ppla") {
            r = log_binomial_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value, nr_segments);
        } else if (loss_function == "beta_binomial_pla") {
            r = log_beta_binomial_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value, nr_segments,
                                        precision);
        } else if (loss_function == "beta_binomial_ppla") {
            r = log_beta_binomial_fixed_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value,
                                              nr_segments, precision);
        } else if (loss_function == "l1") {
            throw std::invalid_argument("loss_function 'l1' is not yet implemented");
        } else {
            throw std::invalid_argument(
                    "loss_function must be one of ['l1', 'l2', 'binomial', 'binomial_pla', 'binomial_ppla', 'beta_binomial_pla', 'beta_binomial_ppla']");
        }

        // Store the result for this tree in a dictionary
        py::dict tree_result;
        tree_result["objective"] = r.objective;
        if (r.usage_matrix.has_value()) {
            tree_result["usage_matrix"] = r.usage_matrix.value();
        }
        if (r.frequency_matrix.has_value()) {
            tree_result["frequency_matrix"] = r.frequency_matrix.value();
        }

        // Append the tree result to the result list
        result.append(tree_result);
    }

    return result;

}

py::dict regress_read_counts(
    const std::vector<std::vector<int>>& adjacency_list,
    const std::vector<std::vector<int>> &variant_matrix, 
    const std::vector<std::vector<int>> &total_matrix, 
    const std::optional<std::vector<std::vector<float>>>& weight_matrix,
    const std::string loss_function,
    int nr_segments,
    float precision
) {
    if (variant_matrix.size() != total_matrix.size()) {
        throw std::invalid_argument("variant_matrix and total_matrix must have the same number of rows");
    }

    if (variant_matrix.size() == 0) {
        throw std::invalid_argument("variant_matrix and total_matrix must be non-empty");
    }

    if (variant_matrix[0].size() != total_matrix[0].size()) {
        throw std::invalid_argument("variant_matrix and total_matrix must have the same number of columns");
    }

    std::vector<int> vertex_map(adjacency_list.size());
    digraph<int> clone_tree;
    for (size_t i = 0; i < adjacency_list.size(); i++) {
        vertex_map[i] = clone_tree.add_vertex(i);
    }

    for (size_t p = 0; p < adjacency_list.size(); p++) {
        for (size_t j = 0; j < adjacency_list[p].size(); j++) {
            size_t c = adjacency_list[p][j];
            clone_tree.add_edge(vertex_map[p], vertex_map[c]);
        }
    }

    int root_value;
    bool seen_root = false;
    for (auto n : clone_tree.nodes()) {
        if (clone_tree.in_degree(n) == 0) {
            root_value = clone_tree[n].data;
            seen_root = true;
            break;
        }
    }

    if (!seen_root) {
        throw std::invalid_argument("no root node found in the adjacency list");
    }

    std::vector<std::vector<float>> weight_matrix_value(variant_matrix.size(), std::vector<float>(variant_matrix[0].size(), 1.0));
    if (weight_matrix.has_value()) {
        weight_matrix_value = weight_matrix.value();
    }

    SolverResult r;
    if (loss_function == "l2") {
        r = l2_solve(vertex_map, variant_matrix, total_matrix, weight_matrix_value, clone_tree, root_value);
    } else if (loss_function == "binomial") {
        r = log_binomial_admm_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value);
    } else if (loss_function == "binomial_pla") {
        r = log_binomial_fixed_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value, nr_segments);
    } else if (loss_function == "binomial_ppla") {
        r = log_binomial_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value, nr_segments);
    } else if (loss_function == "beta_binomial_pla") {
        r = log_beta_binomial_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value, nr_segments, precision);
    } else if (loss_function == "beta_binomial_ppla") {
        r = log_beta_binomial_fixed_solve(vertex_map, variant_matrix, total_matrix, clone_tree, root_value, nr_segments, precision);
    } else if (loss_function == "l1") {
        throw std::invalid_argument("loss_function 'l1' is not yet implemented");
    } else {
        throw std::invalid_argument("loss_function must be one of ['l1', 'l2', 'binomial', 'binomial_pla', 'binomial_ppla', 'beta_binomial_pla', 'beta_binomial_ppla']");
    }

    py::dict result;
    result["objective"] = r.objective;
    if (r.usage_matrix.has_value()) {
        result["usage_matrix"] = r.usage_matrix.value();
    }

    if (r.frequency_matrix.has_value()) {
        result["frequency_matrix"] = r.frequency_matrix.value();
    }

    return result;

}

// A single number: a Python int or float, a NumPy scalar (float32, int64, ...) or a 0-d array.
static bool is_number(const py::handle& h) {
    if (py::isinstance<py::float_>(h) || py::isinstance<py::int_>(h)) return true;
    if (py::isinstance<py::array>(h)) return py::reinterpret_borrow<py::array>(h).ndim() == 0;
    return !py::isinstance<py::sequence>(h) && py::hasattr(h, "__float__");
}

// Instance::error_rate (or error_threshold) from None (empty), a number (one value for every SNV row; 0: empty) or a
// sequence (one per SNV row).
static std::vector<double> error_rates(const py::handle& h) {
    if (h.is_none()) return {};
    if (is_number(h)) {
        const double e = h.cast<double>();
        return e == 0.0 ? std::vector<double>() : std::vector<double>{e};
    }
    return h.cast<std::vector<double>>();
}

// Instance::precision from None (empty), a number (one value for every SNV row; +inf: empty) or a sequence (one per
// SNV row; +inf entries keep the binomial loss of their rows).
static std::vector<double> precisions(const py::handle& h) {
    if (h.is_none()) return {};
    if (is_number(h)) {
        const double s = h.cast<double>();
        return s == std::numeric_limits<double>::infinity() ? std::vector<double>() : std::vector<double>{s};
    }
    return h.cast<std::vector<double>>();
}

// Instance::row_weight from None (empty: 1 on every SNV row), a number (one weight for every SNV row) or a sequence (one
// per SNV row).
static std::vector<double> row_weights(const py::handle& h) {
    if (h.is_none()) return {};
    if (is_number(h)) return {h.cast<double>()};
    return h.cast<std::vector<double>>();
}

// Instance::quad_rows from None (empty) or a sequence of (m, target, weight), m a sequence (or 1-d array) with one value
// per clone.
static std::vector<CopyNumberADMM::Instance::QuadRow> quad_rows_of(const py::handle& h) {
    std::vector<CopyNumberADMM::Instance::QuadRow> out;
    if (h.is_none()) return out;
    for (const auto& item : h.cast<std::vector<std::tuple<std::vector<double>, double, double>>>()) {
        CopyNumberADMM::Instance::QuadRow q;
        q.m = std::get<0>(item);
        q.target = std::get<1>(item);
        q.weight = std::get<2>(item);
        out.push_back(std::move(q));
    }
    return out;
}

py::dict regress_copy_number(
    const std::vector<int>& parent,
    const std::vector<std::vector<std::pair<int, int>>>& states,
    const py::array_t<int, py::array::c_style | py::array::forcecast>& multiplicity,
    const py::array_t<int, py::array::c_style | py::array::forcecast>& segment,
    const py::array_t<double, py::array::c_style | py::array::forcecast>& variant,
    const py::array_t<double, py::array::c_style | py::array::forcecast>& total,
    const std::vector<std::vector<std::tuple<int, int, double>>>& state_fractions,
    const std::optional<std::vector<double>>& mean_copy_number,
    const std::optional<std::vector<double>>& segment_weight,
    double rho,
    double kappa,
    double eps,
    int max_iterations,
    int check_every,
    int polish_steps,
    double alpha,
    bool verbose,
    bool warm_prox,
    int anderson_memory,
    double anderson_reg,
    const std::optional<std::vector<double>>& initial_usages,
    const std::vector<std::tuple<int, double, double>>& node_penalty,
    bool exact_pins,
    const py::object& error_rate,
    const py::object& error_threshold,
    const py::object& precision,
    const py::object& row_weight,
    const py::object& quad_rows,
    const std::optional<std::vector<double>>& row_snvs,
    const std::optional<py::dict>& initial_state,
    bool return_state
) {
    // SNV inputs are NumPy arrays (lists are converted): one copy instead of a conversion per element
    if (multiplicity.ndim() != 2 || multiplicity.shape(1) != static_cast<py::ssize_t>(parent.size()))
        throw std::invalid_argument("multiplicity must be an array of shape (number of SNVs, number of clones)");
    const py::ssize_t n = multiplicity.shape(0), k = multiplicity.shape(1);
    if (segment.size() != n || variant.size() != n || total.size() != n)
        throw std::invalid_argument("segment, variant and total must have one entry per SNV");
    std::vector<std::vector<int>> mult(n);
    const int* m = multiplicity.data();
    for (py::ssize_t i = 0; i < n; ++i) mult[i].assign(m + i * k, m + (i + 1) * k);
    auto vec = [](const py::array_t<int, py::array::c_style | py::array::forcecast>& a) {
        return std::vector<int>(a.data(), a.data() + a.size());
    };
    auto vecd = [](const py::array_t<double, py::array::c_style | py::array::forcecast>& a) {
        return std::vector<double>(a.data(), a.data() + a.size());
    };
    std::vector<double> var = vecd(variant), tot = vecd(total);
    for (py::ssize_t i = 0; i < n; ++i) {
        if (!(var[i] >= 0.0 && var[i] <= tot[i]) || !std::isfinite(tot[i]))
            throw std::invalid_argument("reads must satisfy 0 <= variant <= total (finite)");
    }
    CopyNumberADMM::Instance instance{parent, states, mult, vec(segment), var, tot, state_fractions,
                                      mean_copy_number.value_or(std::vector<double>()),
                                      segment_weight.value_or(std::vector<double>()), node_penalty,
                                      error_rates(error_rate), error_rates(error_threshold), precisions(precision),
                                      row_weights(row_weight), {}};
    instance.quad_rows = quad_rows_of(quad_rows);
    CopyNumberADMM::Options options{rho, kappa, eps, max_iterations, check_every, polish_steps, alpha, verbose, anderson_memory, anderson_reg, warm_prox, {}};
    if (initial_usages) options.initial_usages = *initial_usages;
    options.exact_pins = exact_pins;
    if (row_snvs) instance.row_snvs = *row_snvs;
    if (initial_state) {
        const py::dict& st = *initial_state;
        if (st.contains("frequencies") && !st["frequencies"].is_none()) options.initial_state.frequencies = st["frequencies"].cast<std::vector<double>>();
        if (st.contains("multipliers") && !st["multipliers"].is_none()) options.initial_state.multipliers = st["multipliers"].cast<std::vector<double>>();
        if (st.contains("prox") && !st["prox"].is_none()) options.initial_state.prox = st["prox"].cast<std::vector<double>>();
    }
    options.return_state = return_state;
    CopyNumberADMM::Result r;
    {
        py::gil_scoped_release release;  // independent solves can run on Python threads
        r = CopyNumberADMM::solve(instance, options);
    }

    py::dict result;
    result["usages"] = r.usages;
    result["frequencies"] = r.frequencies;
    result["loss"] = r.loss;
    result["lower_bound"] = r.lower_bound;
    result["gap"] = r.loss - r.lower_bound;
    result["iterations"] = r.iterations;
    result["kappa"] = r.kappa;
    result["anderson_accepted"] = r.anderson_accepted;
    result["anderson_rejected"] = r.anderson_rejected;
    result["converged"] = r.converged;
    result["runtime"] = r.runtime_ms;
    result["setup_ms"] = r.setup_ms;
    result["pins_infeasible"] = r.pins_infeasible;
    if (return_state) {
        py::dict st;
        st["frequencies"] = r.state.frequencies;
        st["multipliers"] = r.state.multipliers;
        st["prox"] = r.state.prox;
        result["state"] = st;
    }
    return result;
}

namespace {
using IntArr = py::array_t<int, py::array::c_style | py::array::forcecast>;
using DblArr = py::array_t<double, py::array::c_style | py::array::forcecast>;

// An Instance from a dict with the keys of regress_copy_number: parent, states, multiplicity, segment,
// variant, total, state_fractions, and optionally mean_copy_number, segment_weight.
CopyNumberADMM::Instance instance_from_dict(const py::dict& d) {
    auto parent = d["parent"].cast<std::vector<int>>();
    auto multiplicity = d["multiplicity"].cast<IntArr>();
    if (multiplicity.ndim() != 2 || multiplicity.shape(1) != static_cast<py::ssize_t>(parent.size()))
        throw std::invalid_argument("multiplicity must be an array of shape (number of SNVs, number of clones)");
    const py::ssize_t n = multiplicity.shape(0), k = multiplicity.shape(1);
    auto segment = d["segment"].cast<IntArr>();
    auto variant = d["variant"].cast<DblArr>();
    auto total = d["total"].cast<DblArr>();
    if (segment.size() != n || variant.size() != n || total.size() != n)
        throw std::invalid_argument("segment, variant and total must have one entry per SNV");
    std::vector<std::vector<int>> mult(n);
    const int* m = multiplicity.data();
    for (py::ssize_t i = 0; i < n; ++i) mult[i].assign(m + i * k, m + (i + 1) * k);
    std::vector<double> var(variant.data(), variant.data() + n), tot(total.data(), total.data() + n);
    for (py::ssize_t i = 0; i < n; ++i) {
        if (!(var[i] >= 0.0 && var[i] <= tot[i]) || !std::isfinite(tot[i]))
            throw std::invalid_argument("reads must satisfy 0 <= variant <= total (finite)");
    }
    CopyNumberADMM::Instance inst;
    inst.parent = parent;
    inst.states = d["states"].cast<std::vector<std::vector<std::pair<int, int>>>>();
    inst.multiplicity = std::move(mult);
    inst.segment = std::vector<int>(segment.data(), segment.data() + n);
    inst.variant = std::move(var);
    inst.total = std::move(tot);
    inst.state_fractions = d["state_fractions"].cast<std::vector<std::vector<std::tuple<int, int, double>>>>();
    if (d.contains("mean_copy_number") && !d["mean_copy_number"].is_none())
        inst.mean_copy_number = d["mean_copy_number"].cast<std::vector<double>>();
    if (d.contains("segment_weight") && !d["segment_weight"].is_none())
        inst.segment_weight = d["segment_weight"].cast<std::vector<double>>();
    if (d.contains("error_rate")) inst.error_rate = error_rates(d["error_rate"]);
    if (d.contains("error_threshold")) inst.error_threshold = error_rates(d["error_threshold"]);
    if (d.contains("precision")) inst.precision = precisions(d["precision"]);
    if (d.contains("row_weight")) inst.row_weight = row_weights(d["row_weight"]);
    if (d.contains("quad_rows")) inst.quad_rows = quad_rows_of(d["quad_rows"]);
    return inst;
}
}

py::dict regress_copy_number_consensus(
    const std::vector<py::dict>& instances,
    const std::vector<std::vector<int>>& node_of,
    double rho,
    const std::optional<std::vector<py::dict>>& init_instances,
    const std::optional<std::vector<std::vector<std::vector<int>>>>& init_nodes,
    const std::optional<std::vector<double>>& z0,
    const std::optional<std::vector<std::vector<double>>>& u0,
    const std::optional<std::vector<std::vector<double>>>& usages0,
    double eps_abs,
    double eps_rel,
    int max_iter,
    double eps_init,
    double eps_decay,
    double eps_floor,
    double eps_ratio,
    bool warm,
    int threads,
    double kappa,
    int max_iterations,
    int check_every,
    int polish_steps,
    double alpha,
    bool warm_prox,
    int anderson_memory,
    double anderson_reg
) {
    CopyNumberADMM::ConsensusProblem pb;
    for (const auto& d : instances) pb.instances.push_back(instance_from_dict(d));
    pb.node_of = node_of;
    if (init_instances) for (const auto& d : *init_instances) pb.init_instances.push_back(instance_from_dict(d));
    if (init_nodes) pb.init_nodes = *init_nodes;
    if (z0) pb.z0 = *z0;
    if (u0) for (const auto& row : *u0) pb.u0.insert(pb.u0.end(), row.begin(), row.end());
    if (usages0) pb.usages0 = *usages0;
    CopyNumberADMM::ConsensusOptions o;
    o.rho = rho; o.eps_abs = eps_abs; o.eps_rel = eps_rel; o.max_iter = max_iter;
    o.eps_init = eps_init; o.eps_decay = eps_decay; o.eps_floor = eps_floor; o.eps_ratio = eps_ratio;
    o.warm = warm; o.threads = threads;
    o.inner.kappa = kappa; o.inner.max_iterations = max_iterations; o.inner.check_every = check_every;
    o.inner.polish_steps = polish_steps; o.inner.alpha = alpha; o.inner.warm_prox = warm_prox;
    o.inner.anderson_memory = anderson_memory; o.inner.anderson_reg = anderson_reg;
    CopyNumberADMM::ConsensusResult r;
    {
        py::gil_scoped_release release;
        r = CopyNumberADMM::solve_consensus(pb, o);
    }
    auto rows = [&](const std::vector<double>& x) {
        std::vector<std::vector<double>> out(r.S);
        for (int s = 0; s < r.S; ++s) out[s].assign(x.begin() + static_cast<size_t>(s) * r.K, x.begin() + static_cast<size_t>(s + 1) * r.K);
        return out;
    };
    py::dict result;
    result["z"] = r.z;
    result["f_local"] = rows(r.f_local);
    result["u"] = rows(r.u);
    result["usages"] = r.usages;
    result["frequencies"] = r.frequencies;
    result["primal"] = r.primal;
    result["dual"] = r.dual;
    result["eps_pri"] = r.eps_pri;
    result["eps_dual"] = r.eps_dual;
    result["eps"] = r.eps;
    result["iterations"] = r.iterations;
    result["calls"] = r.calls;
    result["inner_iterations"] = r.inner_iterations;
    result["converged"] = r.converged;
    result["runtime"] = r.runtime_ms;
    result["setup_ms"] = r.setup_ms;
    result["run_ms"] = r.run_ms;
    return result;
}

namespace {
// (n, m) C-contiguous array of the given type to a row-major vector, checking the shape
template <class T>
std::vector<T> rows_of(const py::handle& h, py::ssize_t& n, py::ssize_t m, const char* what) {
    auto a = py::array_t<T, py::array::c_style | py::array::forcecast>::ensure(h);
    if (!a) throw std::invalid_argument(std::string("pinned tree: cannot convert ") + what + " to an array");
    if (m < 0) {  // 1-d
        if (a.ndim() != 1) throw std::invalid_argument(std::string("pinned tree: ") + what + " must be 1-d");
        n = a.shape(0);
    } else {
        if (a.ndim() != 2 || a.shape(1) != m) throw std::invalid_argument(std::string("pinned tree: ") + what + " has the wrong shape");
        if (n >= 0 && a.shape(0) != n) throw std::invalid_argument(std::string("pinned tree: ") + what + " has the wrong number of rows");
        n = a.shape(0);
    }
    return std::vector<T>(a.data(), a.data() + a.size());
}
}

py::dict regress_copy_number_pinned(
    const std::vector<py::dict>& trees,
    const py::array_t<double, py::array::c_style | py::array::forcecast>& targets,
    double pin_weight,
    const std::optional<std::vector<py::object>>& initial_usages,
    int threads,
    double rho,
    double kappa,
    double eps,
    int max_iterations,
    int check_every,
    int polish_steps,
    double alpha,
    bool warm_prox,
    int anderson_memory,
    double anderson_reg,
    bool exact_pins,
    int exact_max_iterations
) {
    if (targets.ndim() != 2) throw std::invalid_argument("targets must be an array of shape (K, P)");
    const py::ssize_t K = targets.shape(0), P = targets.shape(1);
    std::vector<double> tg(targets.data(), targets.data() + targets.size());
    std::vector<CopyNumberADMM::PinnedTree> pts(trees.size());
    for (size_t i = 0; i < trees.size(); ++i) {
        const py::dict& d = trees[i];
        auto& t = pts[i];
        py::ssize_t k = -1, n = -1, ns = -1, one = -1;
        t.parent = rows_of<int>(d["parent"], k, -1, "parent");
        t.k = static_cast<int>(k);
        t.states = d["states"].cast<std::vector<CopyNumberADMM::State>>();
        t.multiplicity = rows_of<int>(d["multiplicity"], n, k, "multiplicity");
        t.n = static_cast<int>(n);
        t.variant = rows_of<double>(d["variant"], n, P, "variant");
        t.total = rows_of<double>(d["total"], n, P, "total");
        t.mu_states = d["mu_states"].cast<std::vector<CopyNumberADMM::State>>();
        ns = static_cast<py::ssize_t>(t.mu_states.size());
        t.mu = rows_of<double>(d["mu"], ns, P, "mu");
        t.mean_copy_number = rows_of<double>(d["mean_copy_number"], one, -1, "mean_copy_number");
        t.weight = d["weight"].cast<double>();
        one = -1;
        t.pin_nodes = rows_of<int>(d["pin_nodes"], one, -1, "pin_nodes");
        if (d.contains("error_rate") && !d["error_rate"].is_none()) t.error_rate = d["error_rate"].cast<double>();
        if (d.contains("precision")) t.precision = precisions(d["precision"]);
        if (d.contains("row_weight")) t.row_weight = row_weights(d["row_weight"]);
        if (d.contains("quad_multiplicity") && !d["quad_multiplicity"].is_none()) {
            py::ssize_t nq = -1;
            t.quad_multiplicity = rows_of<double>(d["quad_multiplicity"], nq, k, "quad_multiplicity");
            t.quad_target = rows_of<double>(d["quad_target"], nq, P, "quad_target");
            t.quad_weight = rows_of<double>(d["quad_weight"], nq, P, "quad_weight");
            t.nq = static_cast<int>(nq);
        }
        (void)K;
    }
    std::vector<std::vector<double>> u0;
    if (initial_usages) {
        if (initial_usages->size() != trees.size()) throw std::invalid_argument("initial_usages must have one entry per tree");
        u0.resize(trees.size());
        for (size_t i = 0; i < trees.size(); ++i) {
            if ((*initial_usages)[i].is_none()) continue;
            py::ssize_t k = pts[i].k;
            u0[i] = rows_of<double>((*initial_usages)[i], k, P, "initial_usages");
        }
    }
    CopyNumberADMM::Options options{rho, kappa, eps, max_iterations, check_every, polish_steps, alpha, false, anderson_memory, anderson_reg, warm_prox, {}};
    CopyNumberADMM::PinnedResult r;
    {
        py::gil_scoped_release release;
        r = CopyNumberADMM::solve_pinned(pts, static_cast<int>(P), tg, pin_weight, options, threads, u0, exact_pins, exact_max_iterations);
    }
    auto mat = [&](const std::vector<double>& x, py::ssize_t rows) {
        py::array_t<double> a({rows, P});
        std::copy(x.begin(), x.end(), a.mutable_data());
        return a;
    };
    auto imat = [&](const std::vector<int>& x, py::ssize_t rows) {
        py::array_t<int> a({rows, P});
        std::copy(x.begin(), x.end(), a.mutable_data());
        return a;
    };
    py::list F, U;
    for (size_t i = 0; i < pts.size(); ++i) {
        F.append(mat(r.frequencies[i], pts[i].k));
        U.append(mat(r.usages[i], pts[i].k));
    }
    const py::ssize_t T = static_cast<py::ssize_t>(pts.size());
    py::dict result;
    result["frequencies"] = F;
    result["usages"] = U;
    result["loss"] = mat(r.loss, T);
    result["iterations"] = imat(r.iterations, T);
    result["converged"] = imat(r.converged, T);
    result["kept"] = imat(r.kept, T);
    result["fallback"] = imat(r.fallback, T);
    result["exact_loss"] = mat(r.exact_loss, T);
    result["exact_lower_bound"] = mat(r.exact_lower_bound, T);
    result["exact_iterations"] = imat(r.exact_iterations, T);
    result["run_ms"] = r.run_ms;
    result["solve_ms"] = r.solve_ms;
    return result;
}

PYBIND11_MODULE(fastppm, m) {
    m.doc() = "fastppm: fast perfect phylogeny mixture";

    std::string version = std::to_string(FASTPPM_VERSION_MAJOR) + "." +
                          std::to_string(FASTPPM_VERSION_MINOR) + "." +
                          std::to_string(FASTPPM_VERSION_PATCH);

    m.attr("__version__") = version;

    m.def(
        "regress_counts", &regress_read_counts, "Regresses read counts against the perfect phylogeny mixture model",
        py::arg("adjacency_list"), 
        py::arg("variant_matrix"), 
        py::arg("total_matrix"), 
        py::arg("weight_matrix") = std::nullopt,
        py::arg("loss_function") = "binomial",
        py::arg("nr_segments") = 10,
        py::arg("precision") = 2.0
    );

    m.def(
        "regress_counts_multiple_trees", &regress_read_counts_multiple_trees, "Regresses read counts against the perfect phylogeny mixture model for multiple trees",
        py::arg("adjacency_lists"),
        py::arg("variant_matrix"),
        py::arg("total_matrix"),
        py::arg("weight_matrix") = std::nullopt,
        py::arg("loss_function") = "binomial",
        py::arg("nr_segments") = 10,
        py::arg("precision") = 2.0
    );

    m.def(
        "regress_frequencies", &regress_frequencies, "Regresses frequencies against the perfect phylogeny mixture model",
        py::arg("adjacency_list"), 
        py::arg("frequency_matrix"), 
        py::arg("weight_matrix") = std::nullopt,
        py::arg("loss_function") = "l2"
    );

    m.def(
        "regress_copy_number", &regress_copy_number,
        "Copy-number-aware clonal regression (fastppm-CN): binomial loss on SNVs, squared loss on state fractions.\n"
        "variant and total are real-valued reads (0 <= variant <= total). node_penalty is an optional list of\n"
        "(node, target, weight) with weight >= 0 adding sum_j weight_j (f_{node_j} - target_j)^2 to the loss, where\n"
        "f_v is the frequency of node v; like the loss on state fractions (w_s (g - mu)^2), it has no factor 1/2.\n"
        "The reported loss, lower bound and gap include it. exact_pins: the node_penalty entries with weight > 0 are\n"
        "hard constraints f_node = target instead (pins_infeasible is set if they admit no solution\n"
        "or force an infinite loss). error_rate (None: 0): the read-error model, a number for every SNV row or one per\n"
        "row; with rate e > 0 the row's VAF is e + (1 - 2e) y / hat c and -log p, -log(1 - p) are continued below e by\n"
        "their tangents, so the loss is finite on all of R (Instance::error_rate); 0 keeps the binomial loss.\n"
        "error_threshold (None: error_rate): the point tau below which -log is continued by its tangent, a number or one\n"
        "per row (0 <= tau < 1/2, positive where the rate is); a row with rate 0 and tau > 0 continues the binomial\n"
        "loss of y / hat c itself (Instance::error_threshold).\n"
        "precision (None: +inf): the beta-binomial loss, a number for every SNV row or one per row; with a finite\n"
        "precision s > 0 the row's loss is minus the beta-binomial log pmf of v given d with mean p = e + (1 - 2e) y / hat c\n"
        "and precision s, plus log binom(d, v) (it tends to the binomial loss as s -> inf); with tau > 0 each of its\n"
        "two lnGamma differences is continued below tau by its tangent (Instance::precision). +inf keeps the row's\n"
        "binomial or read-error loss bit-identical (the default); so does any precision above 1e100\n"
        "(CopyNumberADMM::kMaxPrecision).\n"
        "row_weight (None: 1): the weight (>= 0) of each SNV row, e.g. the responsibility it carries, a number for every\n"
        "row or one per row; the SNV term of the loss is the sum over rows of row_weight[i] L_i(y_i) for every SNV loss\n"
        "above (Instance::row_weight). A row of weight 0 has loss 0 and keeps its domain (it is the row with reads 0, 0);\n"
        "weight 1 keeps the row's loss bit-identical.\n"
        "quad_rows (None: none): squared-loss rows on arbitrary rows of E, a list of (m, target, weight) with m one value\n"
        "per clone, adding sum_j weight_j (y_j - target_j)^2 with y_j = sum_v m_j(v) u_v (m in the convention of the SNV\n"
        "multiplicities; no factor 1/2, as node_penalty); weight finite and >= 0 (0: loss 0, the row is dropped), target\n"
        "finite. They stay rows with exact_pins and never make the pins infeasible (Instance::quad_rows).\n"
        "row_snvs: per SNV row, the number of SNVs it sums (only the warm start's clip of\n"
        "the VAF uses it). initial_state: dict(frequencies, multipliers, prox) of an earlier run with return_state\n"
        "(result['state']; multipliers unscaled, NaN entries start as without a state), the start of this run.",
        py::arg("parent"),
        py::arg("states"),
        py::arg("multiplicity"),
        py::arg("segment"),
        py::arg("variant"),
        py::arg("total"),
        py::arg("state_fractions"),
        py::arg("mean_copy_number") = std::nullopt,
        py::arg("segment_weight") = std::nullopt,
        py::arg("rho") = 100.0,
        py::arg("kappa") = -1.0,
        py::arg("eps") = 1.0,
        py::arg("max_iterations") = 100000,
        py::arg("check_every") = 10,
        py::arg("polish_steps") = 1,
        py::arg("alpha") = 1.6,
        py::arg("verbose") = false,
        py::arg("warm_prox") = true,
        py::arg("anderson_memory") = 10,
        py::arg("anderson_reg") = 1e-10,
        py::arg("initial_usages") = std::nullopt,
        py::arg("node_penalty") = std::vector<std::tuple<int, double, double>>(),
        py::arg("exact_pins") = false,
        py::arg("error_rate") = py::none(),
        py::arg("error_threshold") = py::none(),
        py::arg("precision") = py::none(),
        py::arg("row_weight") = py::none(),
        py::arg("quad_rows") = py::none(),
        py::arg("row_snvs") = std::nullopt,
        py::arg("initial_state") = std::nullopt,
        py::arg("return_state") = false
    );

    m.def(
        "regress_copy_number_consensus", &regress_copy_number_consensus,
        "Consensus ADMM over per-segment fastppm-CN solves for one sample (see Solvers/CopyNumberADMM/Consensus.h).\n"
        "instances: one dict per segment with the keys parent, states, multiplicity, segment, variant, total,\n"
        "state_fractions (optional mean_copy_number, segment_weight, error_rate, error_threshold, precision, row_weight,\n"
        "quad_rows); node_of[s][c] is the node of cluster c in\n"
        "segment s. init_instances/init_nodes: unpenalized instances for the initialization and, per segment and\n"
        "cluster, the nodes whose frequencies sum to f_c (default: instances and node_of). z0 (K), u0 (S x K) and\n"
        "usages0 (per segment) warm start; max_iter caps the outer iterations. Results do not depend on threads.",
        py::arg("instances"),
        py::arg("node_of"),
        py::arg("rho"),
        py::arg("init_instances") = std::nullopt,
        py::arg("init_nodes") = std::nullopt,
        py::arg("z0") = std::nullopt,
        py::arg("u0") = std::nullopt,
        py::arg("usages0") = std::nullopt,
        py::arg("eps_abs") = 1e-6,
        py::arg("eps_rel") = 1e-3,
        py::arg("max_iter") = 500,
        py::arg("eps_init") = 1.0,
        py::arg("eps_decay") = 0.5,
        py::arg("eps_floor") = 1e-3,
        py::arg("eps_ratio") = 1e-3,
        py::arg("warm") = true,
        py::arg("threads") = 1,
        py::arg("kappa") = -1.0,
        py::arg("max_iterations") = 100000,
        py::arg("check_every") = 10,
        py::arg("polish_steps") = 1,
        py::arg("alpha") = 1.6,
        py::arg("warm_prox") = true,
        py::arg("anderson_memory") = 10,
        py::arg("anderson_reg") = 1e-10
    );

    m.def(
        "regress_copy_number_pinned", &regress_copy_number_pinned,
        "Many independent pinned fastppm-CN solves in one call: for each tree (one segment under one segment tree,\n"
        "all P samples) and each sample p, regress_copy_number on the segment with the rows of positive total in p,\n"
        "data-free nodes contracted, and node_penalty (pin_nodes[c], targets[c, p], pin_weight) for every c (see\n"
        "Solvers/CopyNumberADMM/Pinned.h). Each tree is a dict: parent (k,), states (k pairs), multiplicity (n, k),\n"
        "variant and total (n, P), mu_states (pairs), mu (len(mu_states), P), mean_copy_number (P,), weight,\n"
        "pin_nodes (K,) and optionally error_rate (a number, see regress_copy_number) and precision (a number or one\n"
        "per sample, P; +inf: the binomial loss; see regress_copy_number) and row_weight (a number or one per row, n, the\n"
        "same in every sample; a row of weight 0 is the row with reads 0, 0, dropped like a row with total 0; a dropped row,\n"
        "of weight 0 or total 0, loses its domain here, while regress_copy_number keeps the domain of such a row) and\n"
        "quad_multiplicity (nq, k), quad_target and quad_weight (nq, P): the quad rows of regress_copy_number, per sample\n"
        "(a row of weight 0 in sample p is dropped there; a kept one marks its nodes as used, as an SNV row). targets is (K, P). initial_usages: optional list with, per tree, None or a (k, P) array of\n"
        "usages to warm start from. Returns frequencies and usages (lists of (k, P) arrays over all nodes; usages\n"
        "0 on contracted nodes), loss, iterations, converged, kept (T, P), run_ms, solve_ms. The GIL is released;\n"
        "threads > 1 solves the T x P problems in parallel (results do not depend on threads). exact_pins: the pins\n"
        "are hard constraints f = target (no penalty rows); a problem whose pins are infeasible or that does not\n"
        "converge in exact_max_iterations is solved with the penalty instead (fallback (T, P): 1 not converged, 2 infeasible pins); loss is then\n"
        "the loss without the pin term.",
        py::arg("trees"),
        py::arg("targets"),
        py::arg("pin_weight") = 1e7,
        py::arg("initial_usages") = std::nullopt,
        py::arg("threads") = 1,
        py::arg("rho") = 100.0,
        py::arg("kappa") = -1.0,
        py::arg("eps") = 1.0,
        py::arg("max_iterations") = 100000,
        py::arg("check_every") = 10,
        py::arg("polish_steps") = 1,
        py::arg("alpha") = 1.6,
        py::arg("warm_prox") = true,
        py::arg("anderson_memory") = 10,
        py::arg("anderson_reg") = 1e-10,
        py::arg("exact_pins") = false,
        py::arg("exact_max_iterations") = 5000
    );

    // test access to the SNV row loss of fastppm-CN and to the beta-binomial of the piecewise-linear solver
    m.def("_snv_row_loss", &CopyNumberADMM::snv_row_loss,
          "The SNV loss of one row at p = y / hat c (deriv 0, 1, 2: value, first, second derivative) with precision s\n"
          "(+inf: binomial or read-error loss), error rate e and tangent point tau. For tests.",
          py::arg("p"), py::arg("v"), py::arg("d"), py::arg("s"), py::arg("e") = 0.0, py::arg("tau") = 0.0, py::arg("deriv") = 0);
    m.def("_snv_row_prox_bb", &CopyNumberADMM::snv_row_prox_bb,
          "argmin_p L(p) + r/2 (p - w)^2 of a beta-binomial row. For tests.",
          py::arg("r"), py::arg("w"), py::arg("v"), py::arg("d"), py::arg("s"), py::arg("e") = 0.0, py::arg("tau") = 0.0);
    m.def("_snv_row_h_bb", &CopyNumberADMM::snv_row_h_bb,
          "h_i(beta) of a beta-binomial row: min of L(y) - beta y over [ylo, yhi] (tau > 0) or [0, c]. For tests.",
          py::arg("beta"), py::arg("c"), py::arg("v"), py::arg("d"), py::arg("s"), py::arg("e") = 0.0, py::arg("tau") = 0.0,
          py::arg("ylo") = 0.0, py::arg("yhi") = 0.0);
    m.def("_func_beta_binom_llh", &PiecewiseLinearSolver::FuncBetaBinomLlh,
          "FuncBetaBinomLlh(precision, var, ref, x) of Solvers/PiecewiseLinear/Func.h. For tests.",
          py::arg("precision"), py::arg("var"), py::arg("ref"), py::arg("x"));
}
