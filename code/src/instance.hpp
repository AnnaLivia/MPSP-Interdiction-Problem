// Instance of the APSP interdiction problem.
//
// File format (same as the Python implementation):
//     % comment
//     Budget b
//     tail head length [cost]
// Vertices are integers; they are relabelled 0, ..., n-1 in increasing order.
#pragma once

#include <string>
#include <vector>

namespace apsp {

struct Arc {
    int tail;
    int head;
    double length;
    int cost;
};

struct Instance {
    std::string name;             // file stem
    int n = 0;                    // number of vertices
    int budget = 0;
    std::vector<int> label;       // original label of vertex i
    std::vector<Arc> arcs;        // sorted by (tail, head)
    std::vector<std::vector<int>> out;  // out[u] = ids of the arcs leaving u

    int m() const { return static_cast<int>(arcs.size()); }
    bool unit_costs() const;
    bool integer_lengths() const;
    std::string arc_label(int a) const;   // "u-v" with original labels
};

Instance read_instance(const std::string& path);

// True if every vertex reaches every other one (ignoring the arcs in removed).
bool strongly_connected(const Instance& inst, const std::vector<char>& removed = {});

}  // namespace apsp
