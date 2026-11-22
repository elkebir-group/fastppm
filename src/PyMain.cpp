#include "Lib.h"
#include "DiGraph.h"
#include "CloneTree.h"
#include "Solvers/L2/Solver.h"
#include "Solvers/CopyNumberADMM/Solver.h"
#include "Solvers/CopyNumberADMM/Consensus.h"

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
    const std::vector<std::tuple<int, double, double>>& node_penalty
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
                                      segment_weight.value_or(std::vector<double>()), node_penalty};
    CopyNumberADMM::Options options{rho, kappa, eps, max_iterations, check_every, polish_steps, alpha, verbose, anderson_memory, anderson_reg, warm_prox, {}};
    if (initial_usages) options.initial_usages = *initial_usages;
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
        "The reported loss, lower bound and gap include it.",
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
        py::arg("node_penalty") = std::vector<std::tuple<int, double, double>>()
    );

    m.def(
        "regress_copy_number_consensus", &regress_copy_number_consensus,
        "Consensus ADMM over per-segment fastppm-CN solves for one sample (see Solvers/CopyNumberADMM/Consensus.h).\n"
        "instances: one dict per segment with the keys parent, states, multiplicity, segment, variant, total,\n"
        "state_fractions (optional mean_copy_number, segment_weight); node_of[s][c] is the node of cluster c in\n"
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
}
