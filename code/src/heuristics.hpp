// Primal heuristics (warm starts and research question Q4).
//   betweenness  arcs by decreasing edge betweenness per unit cost (Brandes)
//   greedy       repeatedly interdict the affordable arc increasing the APSP value most
// Arcs whose removal would disconnect the graph are skipped.
#pragma once

#include <string>
#include <vector>

#include "instance.hpp"

namespace apsp {

std::vector<double> edge_betweenness(const Instance& inst);
std::vector<int> betweenness_heuristic(const Instance& inst);
std::vector<int> greedy_heuristic(const Instance& inst);
std::vector<int> run_heuristic(const Instance& inst, const std::string& name);

}  // namespace apsp
