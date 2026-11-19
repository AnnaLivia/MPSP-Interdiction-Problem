// apsp_solve: run the APSP interdiction methods on one or more instances.
//
// Every option that accepts several values produces the cartesian product of
// all combinations (as the Python run.py).  Results are appended to a CSV file
// with the same columns as the Python implementation, plus "Implementation".
//
//   apsp_solve data/instances/small/paper_fig1_b1.txt --model compact
//       --big-m rooted_flow --time-limit 1800 --threads 1

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

#include "big_m.hpp"
#include "enumeration.hpp"
#include "gurobi_c++.h"
#include "instance.hpp"
#include "solver.hpp"

using namespace apsp;
namespace fs = std::filesystem;

namespace {

const char* USAGE = R"(usage: apsp_solve INSTANCE_OR_DIR... [options]

  --model compact|covering ...               (default compact)
  --big-m RULE ...                            paper: top_n1_tight (top), flow, rooted_top (rtop),
                                              rooted_flow (rflow), rooted_detour; baseline: uniform
                                              (default top_n1_tight)
  --big-m-time-limit S                        limit for rooted_detour (default 60)
  --svi off|basic|cardinality ...             supervalid inequalities (covering: always on)
  --svi-cutoff                                with --svi on compact: lazy objective cutoff
                                              obj >= f_best + step at each new best (default off)
  --time-limit S                              Gurobi time limit (default 300)
  --threads K                                 Gurobi threads per run (default 1)
  --gurobi PARAM=VALUE ...                    any Gurobi parameter
  --check-optimum                             compare with brute-force enumeration
  --lp-bound                                  compact: also solve the LP relaxation before the MIP
                                              (columns LP Bound, LP Time)
  --lp-time-limit S                           time limit of that LP (default: --time-limit)
  --jobs K                                    parallel runs (default 1)
  --summary FILE                              CSV file (appended; default results/summary_cpp_<time>.csv)
  --log-dir DIR                               write one Gurobi log per run
  --dump-big-m FILE                           write every entry M(a,w) with c_a <= b and w != head(a)
                                              of every computed rule (CSV, appended)
  --quiet
)";

const std::vector<std::string> COLUMNS = {
    "Code Version", "Implementation", "Instance", "Family", "n", "m", "Budget",
    "Model", "Big-M", "Big-M Max", "SVI", "Gurobi Params",
    "Status", "Objective", "Bound", "Gap", "Root Bound", "Nodes",
    "Big-M Time", "Build Time", "Solver Time", "Total Time",
    "SVIs Added", "Solutions Evaluated", "Time to Best",
    "True Objective", "Big-M Exact", "Brute Force", "Brute Force Time",
    "Matches Optimum", "Interdicted Arcs", "Error",
    // appended later: the columns above keep their order for the older scripts
    "LP Bound", "LP Time", "Big-M Mean", "Big-M Median", "Big-M Zero Share",
    "Certified By", "Search Bound", "SVI Cutoff"};

struct Options {
    std::vector<std::string> inputs;
    std::vector<std::string> models{"compact"};
    std::vector<std::string> big_m{"top_n1_tight"};
    std::vector<std::string> svi{"off"};
    std::vector<std::string> gurobi;
    double big_m_time_limit = 60.0;
    bool check_optimum = false, quiet = false;
    Config base;
    int jobs = 1;
    std::string summary, log_dir, dump_big_m;
};

std::string fmt(double v) {
    if (std::isnan(v)) return "";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream s;
    s << std::setprecision(10) << v;
    return s.str();
}
std::string fmt_bool(bool b) { return b ? "True" : "False"; }

std::string csv_escape(const std::string& s) {
    if (s.find_first_of(",\"\n") == std::string::npos) return s;
    std::string out = "\"";
    for (char c : s) out += (c == '"') ? std::string("\"\"") : std::string(1, c);
    return out + "\"";
}

std::string shell(const std::string& cmd) {
    std::string out;
    FILE* p = popen(cmd.c_str(), "r");
    if (!p) return out;
    char buf[256];
    while (fgets(buf, sizeof buf, p)) out += buf;
    pclose(p);
    while (!out.empty() && (out.back() == '\n' || out.back() == ' ')) out.pop_back();
    return out;
}

std::string code_version() {
    // A battery pins the version at launch (run.sh), so that later commits of
    // results or of the paper do not change the hash of its rows.
    if (const char* v = std::getenv("APSP_CODE_VERSION"))
        if (*v) return v;
    std::string dir = APSP_SOURCE_DIR;
    std::string hash = shell("git -C '" + dir + "' rev-parse --short HEAD 2>/dev/null");
    if (hash.empty()) {  // outside git (e.g. the experiments package): file VERSION
        std::ifstream f(dir + "/VERSION");
        std::string v;
        if (f >> v) return v;
        return "unknown";
    }
    std::string dirty = shell("git -C '" + dir + "' status --porcelain -- . 2>/dev/null");
    return hash + (dirty.empty() ? "" : "-dirty");
}

std::vector<std::string> collect_instances(const std::vector<std::string>& inputs) {
    std::vector<std::string> files;
    for (const auto& in : inputs) {
        if (fs::is_directory(in)) {
            std::vector<std::string> found;
            for (auto& e : fs::recursive_directory_iterator(in))
                if (e.is_regular_file() && e.path().extension() == ".txt") found.push_back(e.path().string());
            std::sort(found.begin(), found.end());
            files.insert(files.end(), found.begin(), found.end());
        } else {
            files.push_back(in);
        }
    }
    return files;
}

Options parse(int argc, char** argv) {
    Options o;
    std::string current;
    std::set<std::string> seen;
    auto list = [&](const std::string& opt) -> std::vector<std::string>* {
        static const std::map<std::string, std::vector<std::string> Options::*> lists = {
            {"--model", &Options::models}, {"--big-m", &Options::big_m},
            {"--svi", &Options::svi},
            {"--gurobi", &Options::gurobi}};
        auto it = lists.find(opt);
        return it == lists.end() ? nullptr : &(o.*(it->second));
    };
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) throw std::invalid_argument("missing value for " + a);
            return argv[++i];
        };
        if (a == "-h" || a == "--help") { std::cout << USAGE; std::exit(0); }
        if (a.rfind("--", 0) == 0) {
            if (auto* l = list(a)) {
                if (!seen.count(a)) { l->clear(); seen.insert(a); }
                current = a;
                continue;
            }
            current.clear();
            if (a == "--big-m-time-limit") o.big_m_time_limit = std::stod(next());
            else if (a == "--svi-cutoff") o.base.svi_cutoff = true;
            else if (a == "--time-limit") o.base.time_limit = std::stod(next());
            else if (a == "--threads") o.base.threads = std::stoi(next());
            else if (a == "--check-optimum") o.check_optimum = true;
            else if (a == "--lp-bound") o.base.lp_bound = true;
            else if (a == "--lp-time-limit") o.base.lp_time_limit = std::stod(next());
            else if (a == "--jobs") o.jobs = std::max(1, std::stoi(next()));
            else if (a == "--summary") o.summary = next();
            else if (a == "--log-dir") o.log_dir = next();
            else if (a == "--dump-big-m") o.dump_big_m = next();
            else if (a == "--quiet") o.quiet = true;
            else throw std::invalid_argument("unknown option " + a);
        } else if (!current.empty()) {
            list(current)->push_back(a);
        } else {
            o.inputs.push_back(a);
        }
    }
    if (o.inputs.empty()) throw std::invalid_argument("no instance given");
    for (const auto& g : o.gurobi) {
        auto eq = g.find('=');
        if (eq == std::string::npos) throw std::invalid_argument("--gurobi expects PARAM=VALUE");
        o.base.gurobi_params.push_back({g.substr(0, eq), g.substr(eq + 1)});
    }
    return o;
}

struct Job {
    int instance;
    Config cfg;
};

}  // namespace

int main(int argc, char** argv) {
    Options opt;
    try {
        opt = parse(argc, argv);
    } catch (std::exception& e) {
        std::cerr << "error: " << e.what() << "\n\n" << USAGE;
        return 2;
    }
    const std::string version = code_version();
    std::vector<std::string> files = collect_instances(opt.inputs);
    std::vector<Instance> instances;
    for (const auto& f : files) instances.push_back(read_instance(f));

    std::vector<Job> jobs;
    for (size_t i = 0; i < instances.size(); ++i)
        for (const auto& model : opt.models) {
            if (model != "compact" && model != "covering")
                throw std::invalid_argument("unknown model " + model);
            std::vector<std::string> svis;
            for (const auto& s : opt.svi) if (model != "covering" || s != "off") svis.push_back(s);
            if (svis.empty()) svis.push_back("basic");
            for (const auto& bm : opt.big_m)
                for (const auto& svi : svis) {
                    Config c = opt.base;
                    c.model = model;
                    c.big_m = bm;
                    c.svi = svi;
                    c.svi_cutoff = opt.base.svi_cutoff && svi != "off" && model != "covering";
                    jobs.push_back({static_cast<int>(i), c});
                }
        }

    for (const auto& job : jobs) {
        if (job.cfg.model != "covering" && job.cfg.svi == "off") continue;
        try {
            check_svi_params(job.cfg);
        } catch (std::exception& e) {
            std::cerr << "error: " << e.what() << "\n";
            return 2;
        }
    }

    if (opt.summary.empty()) {
        auto t = std::time(nullptr);
        char buf[32];
        std::strftime(buf, sizeof buf, "%Y%m%d_%H%M%S", std::localtime(&t));
        opt.summary = std::string(APSP_SOURCE_DIR) + "/../../results/summary_cpp_" + buf + ".csv";
    }
    std::cout << "code version " << version << "\n" << instances.size() << " instances, "
              << jobs.size() << " runs -> " << opt.summary << std::endl;

    // Parallel helper.
    auto parallel = [&](size_t count, const std::function<void(size_t)>& work) {
        std::atomic<size_t> next{0};
        std::vector<std::thread> pool;
        for (int t = 0; t < std::min<int>(opt.jobs, static_cast<int>(count)); ++t)
            pool.emplace_back([&]() {
                for (size_t k; (k = next++) < count;) work(k);
            });
        for (auto& th : pool) th.join();
    };

    // Brute-force optima.
    std::vector<BruteForce> optimum(instances.size());
    if (opt.check_optimum)
        parallel(instances.size(), [&](size_t i) { optimum[i] = brute_force_optimum(instances[i]); });

    // Big-M values, computed once per (instance, rule).
    std::map<std::pair<int, std::string>, std::shared_ptr<BigM>> big_m;
    std::map<std::pair<int, std::string>, std::string> big_m_error;
    {
        std::vector<std::pair<int, std::string>> keys;
        std::set<std::pair<int, std::string>> unique;
        for (const auto& j : jobs)
            if (unique.insert({j.instance, j.cfg.big_m}).second)
                keys.push_back({j.instance, j.cfg.big_m});
        std::mutex mu;
        parallel(keys.size(), [&](size_t k) {
            auto [i, rule] = keys[k];
            try {
                auto bm = std::make_shared<BigM>(compute_big_m(instances[i], rule, opt.big_m_time_limit));
                std::lock_guard<std::mutex> lock(mu);
                big_m[keys[k]] = bm;
            } catch (std::exception& e) {
                std::lock_guard<std::mutex> lock(mu);
                big_m_error[keys[k]] = e.what();
            }
        });
    }

    // Per-entry dump of the penalties (entries as in big_m_stats).
    if (!opt.dump_big_m.empty()) {
        auto dir = fs::path(opt.dump_big_m).parent_path();
        if (!dir.empty()) fs::create_directories(dir);
        bool fresh = !fs::exists(opt.dump_big_m) || fs::file_size(opt.dump_big_m) == 0;
        std::ofstream d(opt.dump_big_m, std::ios::app);
        if (fresh) d << "Code Version,Instance,Big-M,Arc,Tail,Head,Cost,Root,Value\n";
        for (const auto& [key, bm] : big_m) {
            const Instance& inst = instances[key.first];
            for (int w = 0; w < inst.n; ++w)
                for (int a = 0; a < inst.m(); ++a) {
                    const Arc& arc = inst.arcs[a];
                    if (arc.cost > inst.budget || arc.head == w) continue;
                    d << version << "," << inst.name << "," << key.second << "," << a << ","
                      << inst.label[arc.tail] << "," << inst.label[arc.head] << "," << arc.cost << ","
                      << inst.label[w] << "," << fmt(bm->at(w, a)) << "\n";
                }
        }
    }

    fs::create_directories(fs::path(opt.summary).parent_path().empty() ? "." : fs::path(opt.summary).parent_path());
    bool new_file = !fs::exists(opt.summary) || fs::file_size(opt.summary) == 0;
    std::ofstream csv(opt.summary, std::ios::app);
    if (new_file) {
        for (size_t c = 0; c < COLUMNS.size(); ++c) csv << (c ? "," : "") << COLUMNS[c];
        csv << "\n";
    }
    if (!opt.log_dir.empty()) fs::create_directories(opt.log_dir);

    std::mutex out_mu;
    std::atomic<int> failures{0}, time_limits{0};
    std::string gurobi_params;
    for (const auto& g : opt.gurobi) gurobi_params += (gurobi_params.empty() ? "" : " ") + g;

    parallel(jobs.size(), [&](size_t k) {
        const Job& job = jobs[k];
        const Instance& inst = instances[job.instance];
        const Config& cfg = job.cfg;
        std::map<std::string, std::string> row;
        row["Code Version"] = version;
        row["Implementation"] = "cpp";
        row["Instance"] = inst.name;
        row["Family"] = inst.name.substr(0, inst.name.find('_'));
        row["n"] = std::to_string(inst.n);
        row["m"] = std::to_string(inst.m());
        row["Budget"] = std::to_string(inst.budget);
        row["Model"] = cfg.model;
        row["Big-M"] = cfg.big_m;
        row["SVI"] = cfg.svi;
        row["Gurobi Params"] = gurobi_params;
        bool bad = false;

        auto key = std::make_pair(job.instance, cfg.big_m);
        if (big_m_error.count(key)) {
            row["Status"] = "BIG_M_SKIPPED";
            row["Error"] = big_m_error[key];
        } else {
            const BigM& bm = *big_m[key];
            row["Big-M Max"] = fmt(bm.max());
            row["Big-M Time"] = fmt(bm.seconds);
            BigMStats st = big_m_stats(inst, bm);
            row["Big-M Mean"] = fmt(st.mean);
            row["Big-M Median"] = fmt(st.median);
            row["Big-M Zero Share"] = fmt(st.zero_share);
            try {
                GRBEnv env(true);
                env.set(GRB_IntParam_OutputFlag, 0);
                env.start();
                Config c = cfg;
                if (!opt.log_dir.empty())
                    c.log_file = opt.log_dir + "/" + inst.name + "_" + c.model + "_" + c.big_m + "_" +
                                 "svi-" + c.svi + ".log";
                Result r = solve(inst, bm, c, env);
                row["Status"] = r.status;
                row["Objective"] = fmt(r.objective);
                row["Bound"] = fmt(r.bound);
                row["Gap"] = fmt(r.gap);
                row["Root Bound"] = fmt(r.root_bound);
                row["LP Bound"] = fmt(r.lp_bound);
                row["LP Time"] = fmt(r.lp_time);
                row["Nodes"] = fmt(r.nodes);
                row["Build Time"] = fmt(r.build_time);
                row["Solver Time"] = fmt(r.solver_time);
                row["Total Time"] = fmt(bm.seconds + r.build_time + r.solver_time);
                if (cfg.model == "covering" || cfg.svi != "off") {
                    row["SVIs Added"] = std::to_string(r.svis);
                    row["Solutions Evaluated"] = std::to_string(r.evaluated);
                    row["Time to Best"] = fmt(r.time_to_best);
                    row["Certified By"] = r.certified_by;
                    row["Search Bound"] = fmt(r.search_bound);
                    if (cfg.model != "covering") row["SVI Cutoff"] = fmt_bool(cfg.svi_cutoff);
                }
                row["True Objective"] = fmt(r.true_value);
                if (!std::isnan(r.true_value)) row["Big-M Exact"] = fmt_bool(r.big_m_exact);
                std::string arcs;
                for (int a : r.interdicted) arcs += (arcs.empty() ? "" : " ") + inst.arc_label(a);
                row["Interdicted Arcs"] = arcs;
                row["Error"] = r.error;
                bad = !r.error.empty();
                if (opt.check_optimum) {
                    const BruteForce& bf = optimum[job.instance];
                    row["Brute Force"] = fmt(bf.value);
                    row["Brute Force Time"] = fmt(bf.seconds);
                    if (r.status == "OPTIMAL" && r.error.empty()) {
                        bool match = std::fabs(r.true_value - bf.value) <= 1e-6 * std::max(1.0, bf.value) &&
                                     std::fabs(r.objective - bf.value) <= 1e-6 * std::max(1.0, bf.value);
                        row["Matches Optimum"] = fmt_bool(match);
                        bad = bad || !match;
                    }
                }
            } catch (GRBException& e) {
                row["Status"] = "EXCEPTION";
                row["Error"] = "Gurobi: " + e.getMessage();
                bad = true;
            } catch (std::exception& e) {
                row["Status"] = "EXCEPTION";
                row["Error"] = e.what();
                bad = true;
            }
        }
        if (opt.check_optimum && row["Brute Force"].empty()) {
            row["Brute Force"] = fmt(optimum[job.instance].value);
            row["Brute Force Time"] = fmt(optimum[job.instance].seconds);
        }
        if (bad) ++failures;
        if (row["Status"] == "TIME_LIMIT") ++time_limits;

        std::lock_guard<std::mutex> lock(out_mu);
        for (size_t c = 0; c < COLUMNS.size(); ++c) csv << (c ? "," : "") << csv_escape(row[COLUMNS[c]]);
        csv << "\n";
        csv.flush();
        if (!opt.quiet || bad)
            std::cout << "[" << (bad ? "FAIL" : " ok ") << "] " << std::left << std::setw(34) << inst.name
                      << " " << std::setw(8) << cfg.model << " " << std::setw(18) << cfg.big_m << " "
                      << "svi=" << std::setw(11) << cfg.svi << " "
                      << std::setw(13) << row["Status"] << " obj=" << row["Objective"]
                      << " opt=" << row["Brute Force"] << " t=" << row["Total Time"]
                      << (row["Error"].empty() ? "" : "  " + row["Error"]) << std::endl;
    });

    std::cout << "\nDone: " << jobs.size() << " runs, " << failures << " failures, " << time_limits
              << " time limits (not failures). Summary: "
              << opt.summary << std::endl;
    return failures ? 1 : 0;
}
