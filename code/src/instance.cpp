#include "instance.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace apsp {

bool Instance::unit_costs() const {
    return std::all_of(arcs.begin(), arcs.end(), [](const Arc& a) { return a.cost == 1; });
}

bool Instance::integer_lengths() const {
    return std::all_of(arcs.begin(), arcs.end(), [](const Arc& a) {
        return std::fabs(a.length - std::round(a.length)) < 1e-9;
    });
}

std::string Instance::arc_label(int a) const {
    return std::to_string(label[arcs[a].tail]) + "-" + std::to_string(label[arcs[a].head]);
}

Instance read_instance(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);

    struct Raw { int u, v; double l; int c; };
    std::vector<Raw> raw;
    std::set<std::pair<int, int>> seen;
    std::set<int> vertices;
    int budget = -1;
    std::string line;
    int line_number = 0;
    while (std::getline(in, line)) {
        ++line_number;
        auto first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first] == '%') continue;
        std::istringstream ss(line.substr(first));
        if (line.compare(first, 6, "Budget") == 0) {
            std::string word;
            ss >> word >> budget;
            continue;
        }
        Raw r{0, 0, 0.0, 1};
        if (!(ss >> r.u >> r.v >> r.l))
            throw std::runtime_error(path + ":" + std::to_string(line_number) +
                                     ": expected 'tail head length [cost]'");
        if (!(ss >> r.c)) r.c = 1;
        if (r.l <= 0) throw std::runtime_error(path + ": arc lengths must be positive");
        if (r.u == r.v) throw std::runtime_error(path + ": self-loop");
        if (!seen.insert({r.u, r.v}).second) throw std::runtime_error(path + ": parallel arc");
        vertices.insert(r.u);
        vertices.insert(r.v);
        raw.push_back(r);
    }
    if (budget < 0) throw std::runtime_error(path + ": missing 'Budget' line");

    Instance inst;
    inst.name = std::filesystem::path(path).stem().string();
    inst.budget = budget;
    inst.label.assign(vertices.begin(), vertices.end());
    inst.n = static_cast<int>(inst.label.size());
    std::map<int, int> pos;
    for (int i = 0; i < inst.n; ++i) pos[inst.label[i]] = i;
    std::sort(raw.begin(), raw.end(), [](const Raw& a, const Raw& b) {
        return std::make_pair(a.u, a.v) < std::make_pair(b.u, b.v);
    });
    inst.out.assign(inst.n, {});
    for (const Raw& r : raw) {
        inst.out[pos[r.u]].push_back(inst.m());
        inst.arcs.push_back({pos[r.u], pos[r.v], r.l, r.c});
    }
    if (!strongly_connected(inst))
        throw std::runtime_error(inst.name + ": the graph is not strongly connected");
    return inst;
}

bool strongly_connected(const Instance& inst, const std::vector<char>& removed) {
    if (inst.n <= 1) return true;
    auto reach = [&](bool forward) {
        std::vector<std::vector<int>> adj(inst.n);
        for (int a = 0; a < inst.m(); ++a) {
            if (!removed.empty() && removed[a]) continue;
            const Arc& e = inst.arcs[a];
            if (forward) adj[e.tail].push_back(e.head);
            else adj[e.head].push_back(e.tail);
        }
        std::vector<char> seen(inst.n, 0);
        std::vector<int> stack{0};
        seen[0] = 1;
        int count = 1;
        while (!stack.empty()) {
            int u = stack.back();
            stack.pop_back();
            for (int v : adj[u])
                if (!seen[v]) { seen[v] = 1; ++count; stack.push_back(v); }
        }
        return count == inst.n;
    };
    return reach(true) && reach(false);
}

}  // namespace apsp
