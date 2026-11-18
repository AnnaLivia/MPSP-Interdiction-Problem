// Unit tests for the C++ implementation (run with ctest or ./apsp_tests).
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <set>
#include <string>
#include <vector>

#include "big_m.hpp"
#include "enumeration.hpp"
#include "gurobi_c++.h"
#include "instance.hpp"
#include "shortest_paths.hpp"
#include "solver.hpp"

using namespace apsp;
namespace fs = std::filesystem;

static int failures = 0, checks = 0;
#define CHECK(cond, msg)                                                          \
    do {                                                                          \
        ++checks;                                                                 \
        if (!(cond)) {                                                            \
            ++failures;                                                           \
            std::cerr << "FAIL " << __FILE__ << ":" << __LINE__ << "  " << msg << "\n"; \
        }                                                                         \
    } while (0)

static const std::string SMALL = std::string(APSP_SOURCE_DIR) + "/../data/instances/small/";

static GRBEnv& env() {
    static GRBEnv e = [] {
        GRBEnv x(true);
        x.set(GRB_IntParam_OutputFlag, 0);
        x.start();
        return x;
    }();
    return e;
}

static Result run(const Instance& inst, const std::string& model, const std::string& rule,
                  const std::string& sep = "none", const std::string& svi = "off", double value = 0) {
    Config c;
    c.model = model;
    c.big_m = rule;
    c.separation = sep;
    c.svi = svi;
    c.time_limit = 60;
    return solve(inst, compute_big_m(inst, rule, value), c, env());
}

static bool close(double a, double b) { return std::fabs(a - b) <= 1e-6 * std::max(1.0, std::fabs(b)); }

struct Method { std::string model, sep, svi; };
static const std::vector<Method> METHODS = {
    {"compact", "none", "off"}, {"benders", "none", "off"}, {"benders", "root", "off"},
    {"benders", "all", "off"},  {"benders", "freq", "off"}, {"compact", "none", "basic"},
    {"compact", "none", "cardinality"}, {"benders", "none", "basic"}, {"covering", "none", "basic"},
    {"covering", "none", "cardinality"}};

int main() {
    // --- Figure 1: phi = 20 without interdiction.
    {
        Instance fig1 = read_instance(SMALL + "paper_fig1_b0.txt");
        CHECK(close(apsp_value(fig1, {}), 20.0), "Figure 1 APSP value");
        // tree flows: conservation and value
        Dijkstra dj(fig1);
        auto w = removal_weights(fig1, {});
        for (int s = 0; s < fig1.n; ++s) {
            dj.run(s, w);
            auto y = dj.tree_flow(s);
            double value = 0.0;
            std::vector<double> balance(fig1.n, 0.0);
            for (auto [a, c] : y) {
                value += fig1.arcs[a].length * c;
                balance[fig1.arcs[a].head] += c;
                balance[fig1.arcs[a].tail] -= c;
            }
            CHECK(close(value, dj.total()), "tree flow value");
            for (int v = 0; v < fig1.n; ++v)
                if (v != s) CHECK(close(balance[v], 1.0), "flow conservation");
        }
    }

    // --- Enumeration with general costs equals the enumeration of all subsets.
    {
        Instance g = read_instance(SMALL + "paper_fig1_b1.txt");
        for (int a = 0; a < g.m(); ++a) g.arcs[a].cost = 1 + a % 3;
        g.budget = 3;
        std::set<std::vector<int>> visited;
        for_each_interdiction(g, -1, [&](const std::vector<int>& s) {
            std::vector<int> t = s;
            std::sort(t.begin(), t.end());
            visited.insert(t);
            return true;
        });
        // every maximal subset must be visited
        int maximal = 0, found = 0;
        for (int mask = 0; mask < (1 << g.m()); ++mask) {
            int cost = 0;
            std::vector<int> set;
            for (int a = 0; a < g.m(); ++a) if (mask >> a & 1) { cost += g.arcs[a].cost; set.push_back(a); }
            if (cost > g.budget) continue;
            bool is_max = true;
            for (int a = 0; a < g.m(); ++a) if (!(mask >> a & 1) && cost + g.arcs[a].cost <= g.budget) is_max = false;
            if (!is_max) continue;
            ++maximal;
            found += visited.count(set);
        }
        CHECK(maximal == found, "all maximal interdiction sets visited");
    }

    // --- Figure 2 / Example 5.3: optimum 2003 with every exact rule and method.
    {
        Instance fig2 = read_instance(SMALL + "paper_fig2_tight_b1.txt");
        for (const std::string rule : {"sum_all", "top_n1", "top_n1_tight", "longest_path",
                                       "longest_path_tight", "robust_detour", "single_detour"})
            for (const auto& mt : METHODS) {
                Result r = run(fig2, mt.model, rule, mt.sep, mt.svi);
                CHECK(r.valid && r.status == "OPTIMAL" && close(r.objective, 2003) && r.big_m_exact,
                      "Figure 2 with " << mt.model << "/" << mt.sep << "/svi=" << mt.svi << "/" << rule
                                       << ": " << r.objective << " " << r.error);
            }
        // longest_path_tight gives exactly the threshold 999 on arc (1,2); 1000 if strict
        {
            BigM plain = compute_big_m(fig2, "longest_path_tight");
            BigM strict = compute_big_m(fig2, "longest_path_tight", 0.0, 60.0, false, 10.0, true);
            for (int a = 0; a < fig2.m(); ++a)
                if (fig2.arc_label(a) == "1-2")
                    CHECK(close(plain.at(0, a), 999) && close(strict.at(0, a), 1000),
                          "threshold of arc (1,2): " << plain.at(0, a) << " / " << strict.at(0, a));
        }
        // threshold of the strengthened Lemma 5.1: M = 999 is exact, 998 is not
        for (const std::string model : {"compact", "benders"}) {
            Result ok = run(fig2, model, "value", "none", "off", 999);
            CHECK(close(ok.objective, 2003) && close(ok.true_value, 2003), "M = 999 exact (" << model << ")");
            Result bad = run(fig2, model, "value", "none", "off", 998);
            CHECK(bad.objective < 2003 - 0.5 && !bad.big_m_exact, "M = 998 not exact (" << model << ")");
        }
    }

    // --- longest_path_tight (MIP dual bound) equals the DFS enumeration of Lemma 1.
    {
        int compared = 0;
        for (const auto& entry : std::filesystem::directory_iterator(SMALL)) {
            Instance g = read_instance(entry.path().string());
            if (g.n > 10) continue;
            BigM mip = compute_big_m(g, "longest_path_tight");
            BigM dfs = compute_big_m(g, "longest_path_tight_enum");
            bool same = true;
            for (int a = 0; a < g.m(); ++a) same = same && close(mip.at(0, a), dfs.at(0, a));
            CHECK(same, "longest-path MIP = enumeration on " << g.name);
            ++compared;
        }
        CHECK(compared > 20, "longest-path MIP compared on " << compared << " instances");
    }

    // --- Root-dependent big-M values: rooted_detour is valid and componentwise
    //     minimal (brute force on every feasible set), equals detour at w = u,
    //     is zero at w = v, and is dominated by the other rules.
    {
        int checked = 0;
        for (const auto& entry : std::filesystem::directory_iterator(SMALL)) {
            Instance g = read_instance(entry.path().string());
            if (g.n > 7 || g.budget == 0) continue;
            const int m = g.m();
            BigM rd = compute_big_m(g, "rooted_detour"), det = compute_big_m(g, "robust_detour");
            BigM rt = compute_big_m(g, "rooted_top"), top = compute_big_m(g, "top_n1_tight");
            BigM rp = compute_big_m(g, "rooted_path"), pth = compute_big_m(g, "longest_path_tight");
            BigM fl = compute_big_m(g, "flow"), rfl = compute_big_m(g, "rooted_flow");
            // all feasible sets
            std::vector<std::vector<int>> sets;
            std::vector<int> cur;
            std::function<void(int, int)> rec = [&](int st, int left) {
                for (int a = st; a < m; ++a) {
                    if (g.arcs[a].cost > left) continue;
                    cur.push_back(a);
                    sets.push_back(cur);
                    rec(a + 1, left - g.arcs[a].cost);
                    cur.pop_back();
                }
            };
            rec(0, g.budget);
            Dijkstra dj(g);
            // penalized distances from w equal the residual ones for every feasible set?
            auto valid_for = [&](const std::vector<double>& M, int w, const std::vector<int>& set) {
                std::vector<char> removed(m, 0);
                for (int a : set) removed[a] = 1;
                dj.run(w, removal_weights(g, removed));
                std::vector<double> res = dj.dist();
                std::vector<double> wt(m);
                for (int a = 0; a < m; ++a) wt[a] = g.arcs[a].length + (removed[a] ? M[w * m + a] : 0.0);
                dj.run(w, wt);
                for (int t = 0; t < g.n; ++t) if (!close(dj.dist()[t], res[t])) return false;
                return true;
            };
            bool valid = true, minimal = true, dominated = true, at_u = true, at_v = true;
            for (int w = 0; w < g.n; ++w)
                for (const auto& set : sets) valid = valid && valid_for(rd.values, w, set);
            // flow and rooted_flow: valid, between the exact values and top
            std::vector<double> flw(static_cast<size_t>(g.n) * m), rflw(static_cast<size_t>(g.n) * m);
            for (int w = 0; w < g.n; ++w)
                for (int e = 0; e < m; ++e) { flw[w * m + e] = fl.at(w, e); rflw[w * m + e] = rfl.at(w, e); }
            bool flow_ok = true;
            for (int w = 0; w < g.n; ++w)
                for (const auto& set : sets)
                    flow_ok = flow_ok && valid_for(flw, w, set) && valid_for(rflw, w, set);
            for (int e = 0; e < m; ++e)
                for (int w = 0; w < g.n; ++w)
                    flow_ok = flow_ok && fl.at(w, e) + 1e-9 >= det.at(w, e) && rfl.at(w, e) + 1e-9 >= rd.at(w, e) &&
                              rfl.at(w, e) <= fl.at(w, e) + 1e-9 && fl.at(w, e) <= top.at(w, e) + 1e-9;
            CHECK(flow_ok, "flow / rooted_flow valid and between rdetour/detour and top on " << g.name);
            // uniform (n max l): valid, at least detour and top, 0 if c_a > b
            BigM uni = compute_big_m(g, "uniform");
            std::vector<double> unif(static_cast<size_t>(g.n) * m);
            for (int w = 0; w < g.n; ++w)
                for (int e = 0; e < m; ++e) unif[w * m + e] = uni.at(w, e);
            bool uniform_ok = !uni.root_dependent;
            for (int w = 0; w < g.n; ++w)
                for (const auto& set : sets) uniform_ok = uniform_ok && valid_for(unif, w, set);
            for (int e = 0; e < m; ++e)
                uniform_ok = uniform_ok && uni.at(0, e) + 1e-9 >= det.at(0, e) && uni.at(0, e) + 1e-9 >= top.at(0, e) &&
                             (g.arcs[e].cost <= g.budget || uni.at(0, e) == 0.0);
            CHECK(uniform_ok, "uniform valid, at least detour and top, 0 if c_a > b on " << g.name);
            for (int a = 0; a < m; ++a)
                for (int w = 0; w < g.n; ++w) {
                    double v = rd.at(w, a);
                    dominated = dominated && v <= det.at(w, a) + 1e-9 && v <= rt.at(w, a) + 1e-9 &&
                                v <= rp.at(w, a) + 1e-9 && rt.at(w, a) <= top.at(w, a) + 1e-9 &&
                                rp.at(w, a) <= pth.at(w, a) + 1e-9;
                    if (w == g.arcs[a].head) at_v = at_v && v == 0.0;
                    if (w == g.arcs[a].tail && g.arcs[a].cost <= g.budget) at_u = at_u && close(v, det.at(w, a));
                    if (v > 0 && g.n <= 6) {     // decreasing one value by 1 must break validity
                        std::vector<double> M = rd.values;
                        M[w * m + a] -= 1.0;
                        bool still = true;
                        for (const auto& set : sets)
                            if (std::find(set.begin(), set.end(), a) != set.end()) still = still && valid_for(M, w, set);
                        minimal = minimal && !still;
                    }
                }
            CHECK(valid && minimal && dominated && at_u && at_v,
                  "rooted_detour on " << g.name << ": valid " << valid << " minimal " << minimal
                                      << " dominated " << dominated << " w=u " << at_u << " w=v " << at_v);
            // detour = max over the roots of rooted_detour; rflow <= rtop; 0 if c_a > b
            bool max_root = true, rfl_rt = true, zero = true;
            for (int a = 0; a < m; ++a) {
                double mx = 0.0;
                for (int w = 0; w < g.n; ++w) {
                    mx = std::max(mx, rd.at(w, a));
                    rfl_rt = rfl_rt && rfl.at(w, a) <= rt.at(w, a) + 1e-9;
                    if (g.arcs[a].cost > g.budget)
                        for (const BigM* bm : {&rd, &det, &rt, &top, &fl, &rfl}) zero = zero && bm->at(w, a) == 0.0;
                }
                max_root = max_root && close(mx, det.at(0, a));
            }
            CHECK(max_root && rfl_rt && zero, "detour = max_w rdetour " << max_root << ", rflow <= rtop " << rfl_rt
                                                  << ", zero if c_a > b " << zero << " on " << g.name);
            // strict validity is exactly M > eta - l: the strict rooted_detour values
            // max(0, eta - l + 1) leave every interdicted arc with a positive reduced cost
            // (M = 0 is already strict at w = v), and lowering a positive one by 1 creates a tie
            if (g.n <= 6 && g.integer_lengths()) {
                BigM rds = compute_big_m(g, "rooted_detour", 0.0, 60.0, false, 10.0, true);
                auto strict_for = [&](const std::vector<double>& M, int w, const std::vector<int>& set) {
                    std::vector<double> wt(m);
                    std::vector<char> removed(m, 0);
                    for (int a : set) removed[a] = 1;
                    for (int a = 0; a < m; ++a) wt[a] = g.arcs[a].length + (removed[a] ? M[w * m + a] : 0.0);
                    dj.run(w, wt);
                    const std::vector<double>& pi = dj.dist();
                    for (int a : set) {
                        const Arc& e = g.arcs[a];
                        if (std::isfinite(pi[e.tail]) && pi[e.tail] + wt[a] <= pi[e.head] + 1e-9) return false;
                    }
                    return true;
                };
                bool strict_ok = true, strict_min = true, head_zero = true;
                for (int w = 0; w < g.n; ++w)
                    for (const auto& set : sets) strict_ok = strict_ok && strict_for(rds.values, w, set);
                for (int a = 0; a < m; ++a)
                    for (int w = 0; w < g.n; ++w) {
                        if (w == g.arcs[a].head) head_zero = head_zero && rds.at(w, a) == 0.0;
                        if (rds.at(w, a) <= 0.0) continue;
                        std::vector<double> M = rds.values;
                        M[w * m + a] -= 1.0;
                        bool still = true;
                        for (const auto& set : sets)
                            if (std::find(set.begin(), set.end(), a) != set.end()) still = still && strict_for(M, w, set);
                        strict_min = strict_min && !still;
                    }
                CHECK(strict_ok && strict_min && head_zero, "strict rooted_detour on " << g.name << ": strict "
                                                                << strict_ok << " minimal " << strict_min
                                                                << " w=v " << head_zero);
            }
            ++checked;
        }
        CHECK(checked > 20, "root-dependent big-M checked on " << checked << " instances");
    }

    // --- Destination-aware rules on a subset of the roots: the baseline rows are
    //     those of rooted_top / rooted_flow, the rows of the other roots are 0,
    //     and the penalties are at most the baseline.
    {
        int checked = 0;
        for (const auto& entry : std::filesystem::directory_iterator(SMALL)) {
            Instance g = read_instance(entry.path().string());
            if (g.n > 8 || checked >= 12) continue;
            const int m = g.m();
            std::vector<std::vector<int>> dest(g.n);
            for (int w = 0; w < g.n; w += 2) dest[w] = {(w + 1) % g.n, (w + 3) % g.n};
            bool ok = true;
            for (const std::string rule : {"dtop", "dflow"}) {
                BigM base, full = compute_big_m(g, rule == "dtop" ? "rooted_top" : "rooted_flow");
                BigM bm = compute_destination_big_m(g, rule, dest, 60.0, &base);
                for (int w = 0; w < g.n; ++w)
                    for (int a = 0; a < m; ++a) {
                        if (dest[w].empty()) ok = ok && bm.at(w, a) == 0.0 && base.at(w, a) == 0.0;
                        else ok = ok && base.at(w, a) == full.at(w, a) && bm.at(w, a) <= base.at(w, a);
                    }
            }
            CHECK(ok, "destination-aware baseline = rooted rules on the active roots on " << g.name);
            ++checked;
        }
        CHECK(checked >= 12, "destination-aware rules checked on " << checked << " instances");
    }

    // --- single_detour is rejected when two arcs can be interdicted.
    {
        Instance g = read_instance(SMALL + "er_n6_p0.7_L10_unit_s3_b2.txt");
        bool thrown = false;
        try { compute_big_m(g, "single_detour"); } catch (std::invalid_argument&) { thrown = true; }
        CHECK(thrown, "single_detour must be rejected for b = 2");
    }

    // --- Every method against brute force on some small instances.
    {
        std::vector<std::string> files;
        for (auto& e : fs::directory_iterator(SMALL)) {
            std::string name = e.path().filename().string();
            if (name.rfind("er_n6_", 0) == 0 || name.rfind("er_n8_p0.8", 0) == 0 ||
                name.rfind("torus_3x3", 0) == 0)
                files.push_back(e.path().string());
        }
        std::sort(files.begin(), files.end());
        CHECK(!files.empty(), "test instances found");
        for (const auto& f : files) {
            Instance inst = read_instance(f);
            double opt = brute_force_optimum(inst).value;
            for (const std::string rule : {"top_n1_tight", "robust_detour", "rooted_top", "rooted_detour", "flow",
                                           "rooted_flow", "uniform"})
                for (const auto& mt : METHODS) {
                    // SVIs essentially enumerate (Section 6.7): keep the test fast.
                    if ((mt.svi != "off" || mt.model == "covering") && inst.budget > 2) continue;
                    // covering ignores the penalties; uniform with SVIs only slows the test down
                    if (rule == "uniform" && (mt.svi != "off" || mt.model == "covering")) continue;
                    Result r = run(inst, mt.model, rule, mt.sep, mt.svi);
                    CHECK(r.valid && r.status == "OPTIMAL" && close(r.objective, opt) && close(r.true_value, opt),
                          inst.name << " " << mt.model << "/" << mt.sep << "/svi=" << mt.svi << "/" << rule
                                    << ": " << r.objective << " vs " << opt << " " << r.status << " " << r.error);
                }
        }
    }

    // --- Tree cut coefficients (Appendix C): valid for every feasible set (brute force),
    //     at most the standard ones, and Benders with them returns the optimum.
    {
        int checked = 0;
        for (const auto& entry : fs::directory_iterator(SMALL)) {
            Instance g = read_instance(entry.path().string());
            if (g.n > 8 || g.budget == 0) continue;
            const int m = g.m();
            std::vector<std::vector<int>> sets{{}};
            std::vector<int> cur;
            std::function<void(int, int)> rec = [&](int st, int left) {
                for (int a = st; a < m; ++a) {
                    if (g.arcs[a].cost > left) continue;
                    cur.push_back(a);
                    sets.push_back(cur);
                    rec(a + 1, left - g.arcs[a].cost);
                    cur.pop_back();
                }
            };
            rec(0, g.budget);
            for (const std::string rule : {"top_n1_tight", "rooted_flow"}) {
                BigM bm = compute_big_m(g, rule);
                auto B = cut_distance_bounds(g, bm);
                Dijkstra dj(g);
                bool ok = true;
                // trees at the empty set and at every feasible set (as in the integer separation)
                for (const auto& at : sets) {
                    std::vector<double> xa(m, 0.0), wt;
                    for (int a : at) xa[a] = 1.0;
                    for (int w = 0; w < g.n && ok; ++w) {
                        penalized_weights(g, bm.row(w), xa, wt);
                        dj.run(w, wt);
                        SparseFlow y = dj.tree_flow(w);
                        double C = 0.0;
                        for (auto [a, c] : y) C += g.arcs[a].length * c;
                        std::vector<double> gam = tree_cut_coefficients(g, bm, w, y, B[w]);
                        for (auto [a, c] : y) ok = ok && gam[a] <= bm.at(w, a) * c + 1e-9;
                        for (const auto& s2 : sets) {
                            std::vector<char> removed(m, 0);
                            double lhs = C;
                            for (int a : s2) removed[a] = 1, lhs += gam[a];
                            dj.run(w, removal_weights(g, removed));
                            ok = ok && lhs + 1e-9 >= dj.total();
                        }
                    }
                    if (sets.size() > 60) break;   // trees at the empty set only on larger instances
                }
                CHECK(ok, "tree cut coefficients valid and <= standard on " << g.name << " / " << rule);
                double opt = brute_force_optimum(g).value;
                for (const std::string sep : {"none", "all"}) {
                    Config c;
                    c.model = "benders";
                    c.big_m = rule;
                    c.separation = sep;
                    c.cut_coefficients = "tree";
                    c.time_limit = 60;
                    Result r = solve(g, bm, c, env());
                    CHECK(r.valid && r.status == "OPTIMAL" && close(r.objective, opt),
                          "Benders with tree coefficients on " << g.name << " / " << rule << " / " << sep << ": "
                                                                << r.objective << " vs " << opt);
                }
            }
            ++checked;
        }
        CHECK(checked > 10, "tree cut coefficients checked on " << checked << " instances");
    }

    // --- Enumeration with a time limit: complete runs match the unlimited brute force;
    //     a zero time limit stops early and reports an incomplete enumeration.
    {
        int checked = 0;
        for (const auto& entry : fs::directory_iterator(SMALL)) {
            Instance g = read_instance(entry.path().string());
            if (g.n > 8 || g.budget == 0) continue;
            BruteForce full = brute_force_optimum(g), timed = brute_force_optimum(g, 60.0);
            CHECK(timed.complete && close(timed.value, full.value) && timed.evaluated == full.evaluated,
                  "enumeration with time limit on " << g.name);
            ++checked;
        }
        Instance big = read_instance(SMALL + "er_n12_p0.7_L10_unit_s2_b3.txt");
        BruteForce stopped = brute_force_optimum(big, 0.0);
        CHECK(!stopped.complete && stopped.evaluated >= 16 && stopped.evaluated < brute_force_optimum(big).evaluated,
              "enumeration stops at the time limit (" << stopped.evaluated << " sets)");
        CHECK(checked > 10, "enumeration checked on " << checked << " instances");
    }

    // --- Regression: fractional Benders cuts (Gurobi accepted an incumbent
    //     violating a cut when they were added as purgeable user cuts).
    {
        Instance g = read_instance(SMALL + "er_n12_p0.7_L10_unit_s2_b1.txt");
        for (const std::string sep : {"root", "all"}) {
            Result r = run(g, "benders", "top_n1", sep);
            CHECK(r.valid && close(r.objective, 731), "regression fractional cuts (" << sep << "): " << r.objective);
        }
    }

    // --- SVI certification: bound test (integer and fractional data), support test,
    //     and SVI runs (with and without the objective cutoff) against brute force,
    //     each OPTIMAL row flagged by its certificate.
    {
        CHECK(bound_certifies(1638.77, 1638, true) && !bound_certifies(1639.0, 1638, true) &&
                  !bound_certifies(1638.9999999, 1638, true) && bound_certifies(1638.0, 1638, false) &&
                  !bound_certifies(1638.77, 1638, false) && !bound_certifies(NaN, 1638, true) &&
                  !bound_certifies(0.0, -INF, true),
              "bound_certifies tolerances");
        CHECK(close(cutoff_rhs(10, true), 10.5) && cutoff_rhs(10, false) > 10, "cutoff_rhs");
        std::set<std::string> seen;
        for (const std::string name : {"er_n8_p0.7_L10_unit_s1_b2.txt", "torus_3x3_L10_unit_b2.txt",
                                       "paper_fig2_tight_b1.txt", "er_n12_p0.7_L10_unit_s2_b1.txt"}) {
            CHECK(fs::exists(SMALL + name), name);
            if (!fs::exists(SMALL + name)) continue;
            Instance inst = read_instance(SMALL + name);
            const double opt = brute_force_optimum(inst).value;
            for (const std::string model : {"compact", "benders", "covering"})
                for (const std::string svi : {"basic", "cardinality"})
                    for (bool cutoff : {false, true}) {
                        if (cutoff && model == "covering") continue;
                        Config c;
                        c.model = model;
                        c.big_m = "rooted_flow";
                        c.svi = svi;
                        c.svi_cutoff = cutoff;
                        c.time_limit = 60;
                        Result r = solve(inst, compute_big_m(inst, c.big_m), c, env());
                        seen.insert(r.certified_by);
                        CHECK(r.valid && r.status == "OPTIMAL" && close(r.objective, opt) &&
                                  close(r.true_value, opt) && r.certified_by != "-" &&
                                  !(model == "covering" && r.certified_by == "bound"),
                              inst.name << " " << model << "/svi=" << svi << "/cutoff=" << cutoff << ": "
                                        << r.objective << " vs " << opt << " " << r.status << " by "
                                        << r.certified_by << " " << r.error);
                    }
        }
        CHECK(seen.count("bound"), "some SVI run certified by the bound");
        std::cout << "SVI certificates seen:";
        for (const auto& s : seen) std::cout << " " << s;
        std::cout << "\n";
    }

    std::cout << checks - failures << "/" << checks << " checks passed\n";
    return failures ? 1 : 0;
}
