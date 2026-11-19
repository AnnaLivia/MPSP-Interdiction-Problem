#include "solver.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <memory>
#include <string>

#include "gurobi_c++.h"
#include "shortest_paths.hpp"

namespace apsp {

namespace {

using Clock = std::chrono::steady_clock;
double seconds_since(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}

constexpr double TOL = 1e-5;

// Shortest-path trees of all roots for a given (possibly fractional) x.
struct RootFlow {
    double value;     // sum of the penalized distances from the root
    SparseFlow y;     // number of tree paths through each arc
};

class Subproblems {
public:
    Subproblems(const Instance& inst, const BigM& bm) : inst_(inst), bm_(bm), dj_(inst) {}

    // Trees of every root at x (penalized weights l_a + M_wa x_a).
    std::vector<RootFlow> solve(const std::vector<double>& x) {
        std::vector<RootFlow> out(inst_.n);
        if (!bm_.root_dependent) penalized_weights(inst_, bm_.row(0), x, w_);
        for (int r = 0; r < inst_.n; ++r) {
            if (bm_.root_dependent) penalized_weights(inst_, bm_.row(r), x, w_);
            dj_.run(r, w_);
            out[r] = {dj_.total(), dj_.tree_flow(r)};
            if (out[r].value == INF)
                throw std::runtime_error("a vertex is not reachable from root " + std::to_string(r));
        }
        return out;
    }

private:
    const Instance& inst_;
    const BigM& bm_;
    Dijkstra dj_;
    std::vector<double> w_;
};

class Callback : public GRBCallback {
public:
    Callback(const Instance& inst, const BigM& bm, const Config& cfg, Result& res,
             GRBVar* x, GRBLinExpr objective)
        : inst_(inst), bm_(bm), cfg_(cfg), res_(res), x_(x), sub_(inst, bm),
          dijkstra_(inst), objective_(objective), integral_(inst.integer_lengths()) {}

    bool svi() const { return cfg_.model == "covering" || cfg_.svi != "off"; }
    // The bound test needs an objective that bounds the APSP value (not covering).
    bool bound_test() const { return svi() && cfg_.model != "covering"; }

    // Incumbent recorded by the supervalid inequalities.
    double best_value = -INF;
    std::vector<int> best_arcs;
    bool has_best = false;
    // Set when the callback stopped the search because the bound certified f_best.
    bool bound_stop = false;
    double stop_bound = NaN;
    // Set when a cardinality SVI has rhs |supp| + 1: F + Q_|supp| <= f_best, so no
    // decision improves on f_best (every value is <= F + Q_|supp ∩ I|).
    bool support_stop = false;

protected:
    void callback() override {
        try {
            if (where == GRB_CB_MIP) check_bound(getDoubleInfo(GRB_CB_MIP_OBJBND));
            else if (where == GRB_CB_MIPNODE) on_node();
            else if (where == GRB_CB_MIPSOL) on_solution();
        } catch (GRBException& e) {
            res_.error = "callback: " + e.getMessage();
            abort();
        } catch (std::exception& e) {
            res_.error = std::string("callback: ") + e.what();
            abort();
        }
    }

private:
    // Stop as soon as the bound U of the remaining search certifies the external
    // incumbent (see bound_certifies); the status is then fixed after optimize().
    void check_bound(double U) {
        if (!bound_test() || !has_best || bound_stop || support_stop) return;
        if (bound_certifies(U, best_value, integral_)) {
            bound_stop = true;
            stop_bound = U;
            abort();   // GRBCallback::abort = GRBterminate
        }
    }

    void on_node() {
        check_bound(getDoubleInfo(GRB_CB_MIPNODE_OBJBND));
        if (bound_stop || support_stop) return;
        if (getIntInfo(GRB_CB_MIPNODE_STATUS) != GRB_OPTIMAL) return;
        long node = static_cast<long>(getDoubleInfo(GRB_CB_MIPNODE_NODCNT));
        if (node == 0) res_.root_bound = getDoubleInfo(GRB_CB_MIPNODE_OBJBND);
    }

    void on_solution() {
        if (!svi()) return;
        std::unique_ptr<double[]> xr(getSolution(x_, inst_.m()));
        std::vector<double> x(inst_.m());
        for (int a = 0; a < inst_.m(); ++a) x[a] = std::round(xr[a]);
        auto flows = sub_.solve(x);
        add_svi(x, flows);
        if (support_stop) abort();   // the candidate is already cut off by its SVI
        else check_bound(getDoubleInfo(GRB_CB_MIPSOL_OBJBND));
    }

    // The support is taken from shortest-path trees of the residual graph (interdicted
    // arcs removed): with valid big-M values that are not strict, a penalized shortest
    // path may still use an interdicted arc in case of ties.
    void add_svi(const std::vector<double>& x, const std::vector<RootFlow>& penalized) {
        std::vector<char> removed(inst_.m(), 0);
        for (int a = 0; a < inst_.m(); ++a) removed[a] = x[a] > 0.5;
        const std::vector<double> w_res = removal_weights(inst_, removed);
        std::vector<RootFlow> flows(inst_.n);
        for (int w = 0; w < inst_.n; ++w) {
            dijkstra_.run(w, w_res);
            flows[w].value = dijkstra_.total();
            flows[w].y = dijkstra_.tree_flow(w);
        }
        double value = 0.0;
        std::vector<char> in_support(inst_.m(), 0);
        for (const RootFlow& f : flows) {
            value += f.value;
            for (auto [a, c] : f.y) if (c > 0) in_support[a] = 1;
        }
        double penalized_value = 0.0;
        for (const RootFlow& f : penalized) penalized_value += f.value;
        if (std::fabs(penalized_value - value) > 1e-6 * std::max(1.0, value))
            throw std::runtime_error("penalized and residual values differ: the big-M values are "
                                     "not valid, SVIs would be invalid");
        res_.evaluated += 1;
        if (value > best_value + 1e-9) {
            best_value = value;
            best_arcs.clear();
            for (int a = 0; a < inst_.m(); ++a) if (x[a] > 0.5) best_arcs.push_back(a);
            has_best = true;
            res_.time_to_best = getDoubleInfo(GRB_CB_RUNTIME);
            // optional objective cutoff: only improving decisions remain feasible
            if (cfg_.svi_cutoff && bound_test()) addLazy(objective_ >= cutoff_rhs(best_value, integral_));
        }
        int rhs = 1;
        if (cfg_.svi == "cardinality") {
            std::vector<double> q(inst_.m(), 0.0);
            for (int w = 0; w < inst_.n; ++w)
                for (auto [a, c] : flows[w].y) q[a] += bm_.at(w, a) * c;
            std::vector<double> coefs;
            for (int a = 0; a < inst_.m(); ++a) if (in_support[a]) coefs.push_back(q[a]);
            std::sort(coefs.rbegin(), coefs.rend());
            double partial = value;
            int p = 0;
            for (double c : coefs) {
                if (partial + c > best_value + 1e-9) break;
                partial += c;
                ++p;
            }
            rhs = p + 1;
            if (p == static_cast<int>(coefs.size())) support_stop = true;
        }
        GRBLinExpr lhs = 0;
        for (int a = 0; a < inst_.m(); ++a) if (in_support[a]) lhs += x_[a];
        addLazy(lhs >= rhs);
        res_.svis += 1;
    }

    const Instance& inst_;
    const BigM& bm_;
    const Config& cfg_;
    Result& res_;
    GRBVar* x_;
    Subproblems sub_;
    Dijkstra dijkstra_;
    GRBLinExpr objective_;
    bool integral_;
};

std::string status_name(int s) {
    switch (s) {
        case GRB_OPTIMAL: return "OPTIMAL";
        case GRB_TIME_LIMIT: return "TIME_LIMIT";
        case GRB_NODE_LIMIT: return "NODE_LIMIT";
        case GRB_INTERRUPTED: return "INTERRUPTED";
        case GRB_INFEASIBLE: return "INFEASIBLE";
        case GRB_INF_OR_UNBD: return "INF_OR_UNBD";
        case GRB_UNBOUNDED: return "UNBOUNDED";
        case GRB_NUMERIC: return "NUMERIC";
        case GRB_MEM_LIMIT: return "MEM_LIMIT";
        default: return "STATUS_" + std::to_string(s);
    }
}

}  // namespace

bool bound_certifies(double U, double f_best, bool integral) {
    if (std::isnan(U) || std::isinf(f_best)) return false;
    const double eps = 1e-6 * std::max(1.0, std::fabs(f_best));
    return integral ? std::floor(U + eps) <= f_best : U <= f_best + eps;
}

double cutoff_rhs(double f_best, bool integral) {
    return f_best + (integral ? 0.5 : 1e-6 * std::max(1.0, std::fabs(f_best)));
}

void check_svi_params(const Config& cfg) {
    // Parameters that prune or stop on the objective would turn the final infeasible
    // status into a false optimality certificate (or need a Gurobi incumbent, which
    // SVI mode never has); lazy constraints are required.
    static const std::vector<std::string> refused{"cutoff", "bestobjstop", "bestbdstop", "lazyconstraints"};
    for (const auto& [k, v] : cfg.gurobi_params) {
        std::string key = k;
        for (char& ch : key) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
        if (std::find(refused.begin(), refused.end(), key) != refused.end())
            throw std::invalid_argument("Gurobi parameter " + k + " is not allowed with SVIs (covering or --svi)");
    }
}

Result solve(const Instance& inst, const BigM& bm, const Config& cfg, GRBEnv& env) {
    Result res;
    const int n = inst.n, m = inst.m();
    const bool covering = cfg.model == "covering";
    const bool compact = cfg.model == "compact";
    if (!covering && !compact) throw std::invalid_argument("unknown model " + cfg.model);
    const bool svi = covering || cfg.svi != "off";
    if (svi) check_svi_params(cfg);

    auto t_build = Clock::now();

    GRBModel model(env);
    model.set(GRB_IntParam_OutputFlag, cfg.log_file.empty() ? 0 : 1);
    model.set(GRB_IntParam_LogToConsole, 0);
    if (!cfg.log_file.empty()) model.set(GRB_StringParam_LogFile, cfg.log_file);
    model.set(GRB_DoubleParam_TimeLimit, cfg.time_limit);
    model.set(GRB_IntParam_Threads, cfg.threads);
    model.set(GRB_DoubleParam_MIPGap, 0.0);
    for (auto& [k, v] : cfg.gurobi_params) model.set(k, v);

    std::unique_ptr<GRBVar[]> x(model.addVars(m, GRB_BINARY));
    GRBLinExpr budget = 0;
    for (int a = 0; a < m; ++a) budget += inst.arcs[a].cost * x[a];
    model.addConstr(budget <= inst.budget, "budget");

    std::unique_ptr<GRBVar[]> pi;
    auto pi_index = [n](int w, int v) { return w * n + v; };
    GRBLinExpr objective;   // compact objective, used by the optional SVI cutoff

    if (compact) {
        pi.reset(model.addVars(n * n));
        GRBLinExpr obj = 0;
        for (int w = 0; w < n; ++w)
            for (int v = 0; v < n; ++v) {
                if (v == w) pi[pi_index(w, v)].set(GRB_DoubleAttr_UB, 0.0);   // pi_ww = 0
                else obj += pi[pi_index(w, v)];
            }
        for (int w = 0; w < n; ++w)
            for (int a = 0; a < m; ++a) {
                const Arc& e = inst.arcs[a];
                if (e.head == w) continue;               // implied by pi >= 0
                double g = bm.at(w, a);
                GRBLinExpr lhs = pi[pi_index(w, e.head)];
                if (e.tail != w) lhs -= pi[pi_index(w, e.tail)];
                if (g != 0.0) lhs -= g * x[a];
                model.addConstr(lhs <= e.length);
            }
        model.setObjective(obj, GRB_MAXIMIZE);
        objective = obj;
    } else {  // covering
        GRBLinExpr obj = 0;
        for (int a = 0; a < m; ++a) obj += inst.arcs[a].cost * x[a];
        model.setObjective(obj, GRB_MAXIMIZE);
    }
    if (svi) model.set(GRB_IntParam_LazyConstraints, 1);

    if (cfg.svi_cutoff && (!svi || covering))
        throw std::invalid_argument("the SVI cutoff requires --svi with the compact model");
    Callback cb(inst, bm, cfg, res, x.get(), objective);
    model.setCallback(&cb);
    res.build_time = seconds_since(t_build);

    // Pure LP bound: the relaxation is a separate copy (with the same
    // parameters), so the MIP below is not affected.
    if (compact && cfg.lp_bound) {
        model.update();
        GRBModel lp = model.relax();
        lp.set(GRB_DoubleParam_TimeLimit, cfg.lp_time_limit >= 0 ? cfg.lp_time_limit : cfg.time_limit);
        lp.set(GRB_IntParam_Threads, cfg.threads);
        for (auto& [k, v] : cfg.gurobi_params) lp.set(k, v);
        lp.optimize();
        res.lp_time = lp.get(GRB_DoubleAttr_Runtime);
        if (lp.get(GRB_IntAttr_Status) == GRB_OPTIMAL) res.lp_bound = lp.get(GRB_DoubleAttr_ObjVal);
    }

    model.optimize();

    int status = model.get(GRB_IntAttr_Status);
    res.solver_time = model.get(GRB_DoubleAttr_Runtime);
    res.nodes = model.get(GRB_DoubleAttr_NodeCount);
    res.status = status_name(status);
    if (!res.error.empty()) { res.status = "ERROR"; return res; }

    // ---------------------------------------------------------- solution
    std::vector<double> xv(m, 0.0);
    if (svi) {
        if (!cb.has_best) { res.error = "no integer solution was evaluated"; return res; }
        for (int a : cb.best_arcs) xv[a] = 1.0;
        // Every integer candidate is cut off by its own SVI, so Gurobi never keeps an
        // incumbent: the best evaluated decision and its true value f_best are kept by
        // the callback. f_best is proven optimal when the remaining search is
        // exhausted (infeasible) or when the bound U of the remaining search is
        // <= f_best (bound_certifies; tested in the callback, which then terminates,
        // and here at a time limit). Otherwise the bound is max(f_best, U) (covering:
        // the master objective is the cost, no bound on the value, no bound test).
        // With cardinality SVIs it is also proven when an SVI has rhs |supp| + 1
        // (F + Q_|supp| <= f_best: "support"; valid for covering too).
        // OPTIMAL would mean that a candidate was accepted: it is unreachable.
        if (status == GRB_OPTIMAL) {
            res.error += "Gurobi status OPTIMAL in SVI mode (a candidate was not cut off); ";
            res.status = "ERROR";
        }
        const bool infeasible = status == GRB_INFEASIBLE || status == GRB_INF_OR_UNBD;
        double U = NaN;
        const bool by_support = !infeasible && status != GRB_OPTIMAL && cb.support_stop;
        if (!covering && !infeasible && !by_support) {
            if (cb.bound_stop) U = cb.stop_bound;
            else {
                try { U = model.get(GRB_DoubleAttr_ObjBound); } catch (GRBException&) {}
            }
        }
        const bool by_bound = !infeasible && !by_support && status != GRB_OPTIMAL &&
                              (cb.bound_stop || bound_certifies(U, cb.best_value, inst.integer_lengths()));
        const bool proven = infeasible || by_support || by_bound;
        res.status = proven ? "OPTIMAL" : res.status;
        res.certified_by = infeasible ? "infeasible" : by_support ? "support" : by_bound ? "bound" : "-";
        res.search_bound = U;
        res.objective = cb.best_value;
        if (proven) res.bound = cb.best_value;
        else res.bound = covering ? INF : std::isnan(U) ? NaN : std::max(cb.best_value, U);
        res.gap = proven ? 0.0 : (std::isinf(res.bound) || std::isnan(res.bound) ? res.bound
                                   : (res.bound - res.objective) / std::max(1.0, std::fabs(res.objective)));
    } else {
        if (model.get(GRB_IntAttr_SolCount) == 0) { res.error = "no feasible solution found"; return res; }
        res.objective = model.get(GRB_DoubleAttr_ObjVal);
        res.bound = model.get(GRB_DoubleAttr_ObjBound);
        res.gap = model.get(GRB_DoubleAttr_MIPGap);
        for (int a = 0; a < m; ++a) {
            double v = x[a].get(GRB_DoubleAttr_X);
            if (std::fabs(v - std::round(v)) > TOL) res.error += "x not integral; ";
            xv[a] = std::round(v);
        }
    }

    int used = 0;
    std::vector<char> removed(m, 0);
    for (int a = 0; a < m; ++a)
        if (xv[a] > 0.5) { res.interdicted.push_back(a); removed[a] = 1; used += inst.arcs[a].cost; }
    if (used > inst.budget) res.error += "budget violated; ";

    Subproblems sub(inst, bm);
    auto flows = sub.solve(xv);
    double penalized = 0.0;
    for (int w = 0; w < n; ++w) {
        penalized += flows[w].value;
        if (!svi) {
            double model_root = 0.0;
            if (compact) for (int v = 0; v < n; ++v) model_root += pi[pi_index(w, v)].get(GRB_DoubleAttr_X);
            if (model_root > flows[w].value + TOL * std::max(1.0, flows[w].value))
                res.error += "root " + std::to_string(w) + " exceeds its penalized value; ";
        }
    }
    if (res.objective > penalized + TOL * std::max(1.0, penalized))
        res.error += "objective exceeds the penalized APSP value of the solution; ";
    res.penalized_value = penalized;
    res.true_value = apsp_value(inst, removed);
    res.big_m_exact = std::fabs(res.true_value - penalized) <= TOL * std::max(1.0, res.true_value);
    res.valid = res.error.empty();
    return res;
}

}  // namespace apsp
