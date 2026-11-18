"""Generate the paper tables and performance profile from reproduced runs.

Run the four supplied batteries first.  Their per-run CSV files must be in
``results/primary_experiments/runs``, ``results/extended_experiments/runs``, ``results/svi/runs``, and
``results/seed2/runs``.  Their file names encode the experiment identifier.

The script writes the paper-facing tables ``tab_e1.tex``, ``tab_e2.tex``,
``tab_e3.tex``, ``tab_e5.tex`` and ``tab_iw.tex`` plus
``fig_e1_solved.pdf``.  The E2 table is computed from the coefficient dumps
created by the corresponding runs in ``results/primary_experiments/dump``.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import statistics
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
TABLES = ROOT / "results" / "paper_outputs" / "tables"
FIGURES = ROOT / "results" / "paper_outputs" / "figures"
TIME_LIMIT = 1800.0

RULES = (
    ("uniform", r"$M_{\texttt{unif}}$"),
    ("top_n1_tight", r"$M_{\texttt{top}}$"),
    ("rooted_top", r"$M_{\texttt{rtop}}$"),
    ("flow", r"$M_{\texttt{flow}}$"),
    ("rooted_flow", r"$M_{\texttt{rflow}}$"),
)
LEVELS = (("d1", "$1$"), ("d10p", r"$10\%$"),
          ("d25p", r"$25\%$"), ("d50p", r"$50\%$"),
          ("dall", "$n-1$"))
BLOCKS = (("e3", 41, 5, r"$n_0\le60$"),
          ("e3b", 20, 10, r"$70\le n_0\le100$"))


def load_rows(results: Path) -> list[dict[str, str]]:
    """Read per-run solver CSVs and attach experiment/file metadata."""
    rows: list[dict[str, str]] = []
    for block in ("primary_experiments", "extended_experiments", "svi", "seed2"):
        run_directory = results / block / "runs"
        for path in sorted(run_directory.glob("*.csv")):
            with path.open(encoding="utf-8-sig", newline="") as text:
                for row in csv.DictReader(text):
                    if not row.get("Model") or not row.get("Status"):
                        continue
                    row["Experiment"] = path.stem.split("__", maxsplit=1)[0].upper()
                    row["Run File"] = path.stem
                    row["Block"] = block
                    rows.append(row)
    return rows


def number(value: str | None) -> float | None:
    try:
        result = float(value or "")
    except ValueError:
        return None
    return result if math.isfinite(result) else None


def gmean(values: list[float | None]) -> float | None:
    finite = [value for value in values if value is not None]
    if not finite:
        return None
    if any(value < 0 for value in finite):
        raise ValueError("Geometric means require nonnegative values")
    if any(value == 0 for value in finite):
        return 0.0
    return math.exp(statistics.mean(math.log(value) for value in finite))


def mean(values: list[float | None]) -> float | None:
    finite = [value for value in values if value is not None]
    return statistics.mean(finite) if finite else None


def median(values: list[float | None]) -> float | None:
    finite = [value for value in values if value is not None]
    return statistics.median(finite) if finite else None


def optimal_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Rows whose configuration solved the instance to proven optimality."""
    return [row for row in rows if row["Status"] == "OPTIMAL"]


def fmt(value: float | None, digits: int = 1) -> str:
    return "--" if value is None else f"{value:.{digits}f}"


def solved(count: int, total: int) -> str:
    """Format an optimal count together with its percentage of the block."""
    return f"{count} ({100.0 * count / total:.1f}\\%)"


def solver_time(row: dict[str, str]) -> float:
    """Model-building and solver time, excluding penalty computation."""
    total = number(row.get("Total Time"))
    penalty = number(row.get("Big-M Time")) or 0.0
    if row["Status"] != "OPTIMAL" or total is None:
        return TIME_LIMIT
    return min(TIME_LIMIT, max(0.0, total - penalty))


def method_time(row: dict[str, str]) -> float:
    """Whole method time for compact/covering comparisons."""
    if row.get("Model") == "covering":
        return solver_time(row)
    total = number(row.get("Total Time"))
    penalty = number(row.get("Big-M Time")) or 0.0
    if row["Status"] != "OPTIMAL" or total is None:
        return TIME_LIMIT + penalty
    return total


def final_gap(row: dict[str, str]) -> float | None:
    bound = number(row.get("Bound"))
    objective = number(row.get("True Objective")) or number(row.get("Objective"))
    if row["Status"] == "OPTIMAL" or bound is None or not objective:
        return None
    return 100.0 * (bound - objective) / objective


def instance_size(stem: str) -> int:
    match = re.search(r"_n(\d+)_", stem)
    if match:
        return int(match.group(1))
    match = re.search(r"_(\d+)x(\d+)_", stem)
    return int(match.group(1)) * int(match.group(2)) if match else 0


def write(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def zbest(rows: list[dict[str, str]]) -> dict[str, float]:
    best: dict[str, float] = defaultdict(float)
    for row in rows:
        value = number(row.get("True Objective"))
        if value is None and row["Status"] == "OPTIMAL":
            value = number(row.get("Objective"))
        if value is not None:
            best[row["Instance"]] = max(best[row["Instance"]], value)
    return best


def e2_dump_names() -> set[str]:
    """Return the coefficient-dump file names prescribed by the E2 run list."""
    runlist = ROOT / "code" / "experiments" / "runlists" / "primary_experiments.txt"
    names: set[str] = set()
    for raw_line in runlist.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        run_id = line.split(maxsplit=1)[0]
        if run_id.startswith("e2__"):
            names.add(f"{run_id}.csv")
    if not names:
        raise ValueError(f"No E2 runs found in {runlist}")
    return names


def write_e2(results: Path) -> None:
    """Write the exact penalty-coefficient comparison of experiment E2."""
    expected_dumps = e2_dump_names()
    dump_directory = results / "primary_experiments" / "dump"
    available_dumps = {path.name: path for path in dump_directory.glob("e2__*.csv")}
    missing_dumps = sorted(expected_dumps - set(available_dumps))
    if missing_dumps:
        preview = ", ".join(missing_dumps[:5])
        suffix = " ..." if len(missing_dumps) > 5 else ""
        raise ValueError(
            f"E2 incomplete: {len(missing_dumps)} coefficient dumps are missing from "
            f"{dump_directory} ({preview}{suffix})"
        )

    entries: dict[tuple[str, str, str], dict[str, float]] = defaultdict(dict)
    for name in sorted(expected_dumps):
        with available_dumps[name].open(encoding="utf-8-sig", newline="") as text:
            for row in csv.DictReader(text):
                entries[(row["Instance"], row["Arc"], row["Root"])][row["Big-M"]] = float(row["Value"])

    reference = "rooted_detour"
    keys = [key for key, values in entries.items() if reference in values]
    if not keys:
        raise ValueError(f"No {reference} coefficients found in {dump_directory}")

    diagnostics: list[str] = []
    lines = [
        "% Generated by code/generate_paper_outputs.py from E2 coefficient dumps.",
        f"% Exact comparison on {len(expected_dumps)} instances and {len(keys)} arc-root entries.",
        r"\begin{tabular}{@{}l r r rrr r@{}}",
        r"  \toprule",
        r"  & & & \multicolumn{3}{c}{$M(a,w)/\eta(a,w)$} & \\",
        r"  \cmidrule{4-6}",
        r"  Rule & $=\eta$ (\%) & & mean & median & max & $\sum M/\sum\eta$\\",
        r"  \midrule",
    ]
    per_instance: dict[tuple[str, str], list[float]] = defaultdict(lambda: [0, 0, 0.0, 0.0])
    for rule, label in RULES:
        rule_keys = [key for key in keys if rule in entries[key]]
        if len(rule_keys) != len(keys):
            raise ValueError(
                f"E2 incomplete coefficients for {rule}: {len(rule_keys)} of {len(keys)} entries"
            )
        equal = sum(abs(entries[key][rule] - entries[key][reference]) <= 1e-9 for key in rule_keys)
        ratios = [
            entries[key][rule] / entries[key][reference]
            for key in rule_keys if entries[key][reference] > 0
        ]
        total_rule = sum(entries[key][rule] for key in rule_keys)
        total_reference = sum(entries[key][reference] for key in rule_keys)
        below_reference = sum(
            entries[key][rule] < entries[key][reference] - 1e-9 for key in rule_keys
        )
        reference_zero = sum(
            entries[key][reference] == 0 and entries[key][rule] > 0 for key in rule_keys
        )
        diagnostics.append(
            f"% {rule}: {len(rule_keys)} entries, {reference_zero} with eta = 0 < M, "
            f"{below_reference} with M < eta (must be 0)"
        )
        for key in rule_keys:
            cell = per_instance[key[0], rule]
            cell[0] += 1
            cell[1] += abs(entries[key][rule] - entries[key][reference]) <= 1e-9
            cell[2] += entries[key][rule]
            cell[3] += entries[key][reference]
        cells = [
            fmt(100.0 * equal / len(rule_keys)),
            "",
            fmt(mean(ratios), 2),
            fmt(median(ratios), 2),
            fmt(max(ratios) if ratios else None, 2),
            fmt(total_rule / total_reference if total_reference else None, 2),
        ]
        lines.append(f"  {label} & " + " & ".join(cells) + r"\\")
    lines += [r"  \bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_e2.tex", lines[:2] + diagnostics + lines[2:])

    entries_path = TABLES / "e2_entries.csv"
    with entries_path.open("w", encoding="utf-8", newline="") as text:
        writer = csv.writer(text)
        writer.writerow(["Instance", "Penalty rule", "Entries", "Equal to eta", "Sum M", "Sum eta"])
        for (instance, rule), values in sorted(per_instance.items()):
            writer.writerow([instance, rule, values[0], values[1], f"{values[2]:.10g}", f"{values[3]:.10g}"])


def write_e1(rows: list[dict[str, str]]) -> dict[str, dict[str, dict[str, str]]]:
    e1 = [row for row in rows if row["Experiment"] == "E1" and row["Model"] == "compact"]
    by: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    for row in e1:
        by[row["Big-M"]][row["Instance"]] = row
    expected = 229 * len(RULES)
    if len(e1) != expected:
        raise ValueError(f"E1 incomplete: found {len(e1)}, expected {expected}")
    best = zbest(e1)
    instances = set().union(*(set(group) for group in by.values()))

    def common(column: str) -> list[str]:
        return [
            instance for instance in instances
            if best.get(instance)
            and all(instance in by[key] and number(by[key][instance].get(column)) is not None
                    for key, _ in RULES)
        ]

    lp_instances, root_instances = common("LP Bound"), common("Root Bound")
    lines = [
        "% Generated by code/generate_paper_outputs.py (E1).",
        f"% LP gap over {len(lp_instances)} common instances; root gap over {len(root_instances)} common instances.",
        "% Search time and nodes use only instances solved by the corresponding rule; penalty time uses all instances.",
        r"\begin{tabular}{@{}l rrr r rrr r rrr@{}}",
        r"  \toprule",
        r"  & \multicolumn{3}{c}{search} & & \multicolumn{3}{c}{gap (\%)} & &",
        r"    \multicolumn{3}{c}{penalties}\\",
        r"  \cmidrule{2-4}\cmidrule{6-8}\cmidrule{10-12}",
        r"  Rule & solved & time & nodes & & LP & root & final & &",
        r"    mean & zero & time\\",
        r"  \midrule",
    ]
    uniform = by["uniform"]
    for key, name in RULES:
        group = by[key]
        values = list(group.values())
        solved_values = optimal_rows(values)
        lp_gap = mean([
            100.0 * (number(group[instance].get("LP Bound")) - best[instance]) / best[instance]
            for instance in lp_instances
        ])
        root_gap = mean([
            100.0 * (number(group[instance].get("Root Bound")) - best[instance]) / best[instance]
            for instance in root_instances
        ])
        relative_penalty = mean([
            100.0 * number(row.get("Big-M Mean"))
            / number(uniform[row["Instance"]].get("Big-M Mean"))
            for row in values
            if number(row.get("Big-M Mean")) is not None
            and number(uniform[row["Instance"]].get("Big-M Mean"))
        ])
        zero_share = mean([100.0 * number(row.get("Big-M Zero Share")) for row in values
                           if number(row.get("Big-M Zero Share")) is not None])
        penalty_times = [max(1e-4, number(row.get("Big-M Time")) or 1e-4) for row in values]
        penalty_time = math.exp(statistics.mean(math.log(value) for value in penalty_times))
        solved_count = sum(row["Status"] == "OPTIMAL" for row in values)
        cells = [
            solved(solved_count, len(values)),
            fmt(gmean([solver_time(row) for row in solved_values])),
            fmt(gmean([number(row.get("Nodes")) for row in solved_values]), 0), "",
            fmt(lp_gap), fmt(root_gap), fmt(median([final_gap(row) for row in values])), "",
            fmt(relative_penalty), fmt(zero_share), fmt(penalty_time, 3),
        ]
        lines.append(f"  {name} & " + " & ".join(cells) + r"\\")
    lines += [r"  \bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_e1.tex", lines)
    return by


def write_e5(rows: list[dict[str, str]]) -> None:
    small = {path.stem for path in (DATA / "instances" / "small").glob("*.txt")}
    scaling = {
        path.stem for path in (DATA / "instances" / "scaling").glob("*.txt")
        if "_s2_" not in path.stem and instance_size(path.stem) <= 50
    }

    def select(rule: str, cutoff: bool):
        return lambda row: (row["Experiment"] == "S5" and row["Model"] == "compact"
                            and row["Big-M"] == rule and row.get("SVI Cutoff")
                            == ("True" if cutoff else "False"))

    configurations = (
        (r"compact, $M_{\texttt{top}}$", lambda row: row["Experiment"] in {"E1", "E2"}
         and row["Model"] == "compact" and row["Big-M"] == "top_n1_tight" and row.get("SVI") == "off"),
        (r"compact, $M_{\texttt{top}}$ + cardinality SVIs", select("top_n1_tight", False)),
        (r"compact, $M_{\texttt{top}}$ + cardinality SVIs + cutoff", select("top_n1_tight", True)),
        (r"compact, $M_{\texttt{rflow}}$", lambda row: row["Experiment"] in {"E1", "E2"}
         and row["Model"] == "compact" and row["Big-M"] == "rooted_flow" and row.get("SVI") == "off"),
        (r"compact, $M_{\texttt{rflow}}$ + cardinality SVIs", select("rooted_flow", False)),
        (r"compact, $M_{\texttt{rflow}}$ + cardinality SVIs + cutoff", select("rooted_flow", True)),
        ("covering (basic SVIs)", lambda row: row["Experiment"] in {"E5", "E5B"}
         and row["Model"] == "covering"),
    )
    lines = [
        "% Generated by code/generate_paper_outputs.py (E1, E2, E5, E5b, S5).",
        "% Time and evaluated-interdiction means use only instances solved by the corresponding configuration.",
        r"\begin{tabular}{@{}l rrrr r rrrr@{}}",
        r"  \toprule",
        r"  & \multicolumn{4}{c}{small ($108$)} & &",
        r"    \multicolumn{4}{c}{scaling, $n_0\le50$ ($124$)}\\",
        r"  \cmidrule{2-5}\cmidrule{7-10}",
        r"  Configuration & solved & time & gap & eval. & & solved & time & gap & eval.\\",
        r"  \midrule",
    ]
    for name, predicate in configurations:
        cells: list[str] = []
        for block in (small, scaling):
            selected = {row["Instance"]: row for row in rows
                        if row["Instance"] in block and predicate(row)}
            if len(selected) != len(block):
                raise ValueError(f"Incomplete E5 data for {name}: {len(selected)} of {len(block)}")
            values = list(selected.values())
            solved_values = optimal_rows(values)
            gaps = [final_gap(row) for row in values]
            has_unbounded_gap = any(row["Status"] != "OPTIMAL" and number(row.get("Bound")) is None
                                    for row in values)
            gap = r"$\infty$" if has_unbounded_gap else fmt(median(gaps))
            cells += [
                solved(sum(row["Status"] == "OPTIMAL" for row in values), len(values)),
                fmt(gmean([method_time(row) for row in solved_values]), 2),
                gap,
                fmt(gmean([number(row.get("Solutions Evaluated")) for row in solved_values]), 0)
                if any(number(row.get("Solutions Evaluated")) is not None for row in solved_values) else "--",
            ]
            if block is small:
                cells.append("")
        lines.append(f"  {name} & " + " & ".join(cells) + r"\\")
    lines += [r"  \bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_e5.tex", lines)


def e3_metadata(row: dict[str, str]) -> tuple[str, str, str, str] | None:
    parts = row["Run File"].split("__")
    experiment = parts[0].lower()
    if experiment in {"e3", "e3b"} and len(parts) == 4:
        return experiment, parts[1], parts[2], parts[3]
    if experiment == "e3c" and len(parts) == 4:
        roots, level = parts[2].split("_", maxsplit=1)
        block = "e3" if roots == "r5" else "e3b"
        return block, parts[1], level, "covering"
    return None


def write_e3(rows: list[dict[str, str]]) -> None:
    by: dict[tuple[str, str, str], dict[str, dict[str, str]]] = defaultdict(dict)
    best: dict[tuple[str, str], float] = defaultdict(float)
    for row in rows:
        meta = e3_metadata(row)
        if meta is None:
            continue
        block, instance, level, tag = meta
        by[block, level, tag][instance] = row
        value = number(row.get("Objective"))
        if value is not None:
            best[instance, level] = max(best[instance, level], value)

    lines = [
        "% Generated by code/generate_paper_outputs.py (E3, E3b, E3c).",
        "% Both time columns use geometric means over instances solved by the corresponding configuration; total includes penalty computation for compact.",
        r"\begin{tabular}{@{}l r r rrrr r rrrr r rr@{}}",
        r"  \toprule",
        r"  & & & \multicolumn{4}{c}{compact, $M_{\texttt{rflow}}$} & &",
        r"    \multicolumn{4}{c}{compact, hybrid} & &",
        r"    \multicolumn{2}{c}{covering (basic SVIs)}\\",
        r"  \cmidrule{4-7}\cmidrule{9-12}\cmidrule{14-15}",
        r"  $\card{\mathcal T_w}$ & reduced (\%) & & solved & time & total & LP gap & &",
        r"    solved & time & total & LP gap & & solved & total\\",
    ]
    for block, count, roots, block_label in BLOCKS:
        lines += [r"  \midrule",
                  rf"  \multicolumn{{15}}{{@{{}}l}}{{{block_label}, ${count}$ instances, "
                  rf"$\card{{\mathcal R}}={roots}$}}\\"]
        for level, label in LEVELS:
            base, hybrid, covering = (by[block, level, tag] for tag in ("rflow", "dflow", "covering"))
            groups = (base, hybrid, covering)
            if any(len(group) != count for group in groups) or not (base.keys() == hybrid.keys() == covering.keys()):
                raise ValueError(f"Incomplete E3 data for {block}, {level}")
            common = [
                instance for instance in base
                if number(base[instance].get("LP Bound")) is not None
                and number(hybrid[instance].get("LP Bound")) is not None and best[instance, level]
            ]
            reduced = mean([100.0 * number(row.get("Below Base Share")) for row in hybrid.values()
                            if number(row.get("Below Base Share")) is not None])
            cells = [label, fmt(reduced), ""]
            for group in (base, hybrid):
                values = list(group.values())
                gap = mean([
                    100.0 * (number(group[instance].get("LP Bound")) - best[instance, level])
                    / best[instance, level]
                    for instance in common
                ])
                cells += [
                    solved(sum(row["Status"] == "OPTIMAL" for row in values), count),
                    fmt(gmean([solver_time(row) for row in optimal_rows(values)]), 2),
                    fmt(gmean([method_time(row) for row in optimal_rows(values)]), 3),
                    fmt(gap),
                    "",
                ]
            values = list(covering.values())
            cells += [
                solved(sum(row["Status"] == "OPTIMAL" for row in values), count),
                fmt(gmean([method_time(row) for row in optimal_rows(values)]), 2),
            ]
            lines.append("  " + " & ".join(cells) + r"\\")
    lines += [r"  \bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_e3.tex", lines)


def write_iw(rows: list[dict[str, str]]) -> None:
    index = {
        row["instance"].removesuffix(".txt"): row
        for row in csv.DictReader(open(DATA / "instances" / "iw_grid" / "index.csv", encoding="utf-8"))
    }
    methods = (
        ("covering", "covering (basic SVIs)"),
        ("dflow", "compact, hybrid"),
        ("dflow_svi", "compact, hybrid + card.\\ SVIs"),
        ("dflow_svi_cut", "compact, hybrid + card.\\ SVIs + cutoff"),
    )
    cells: dict[tuple[int, int, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        parts = row["Run File"].split("__")
        if parts[0].lower() != "siw" or len(parts) != 3:
            continue
        instance, tag = parts[1], parts[2]
        meta = index[instance]
        cells[int(meta["m"]), int(meta["k"]), tag].append(row)
    lines = [
        "% Generated by code/generate_paper_outputs.py (SIW).",
        r"\begin{tabular}{@{}lr rr r rr r rr r rr@{}}",
        r"  \toprule",
        r"  & & \multicolumn{2}{c}{covering (basic SVIs)} & & \multicolumn{2}{c}{compact, hybrid} & & \multicolumn{2}{c}{compact, hybrid + card.\ SVIs} & & \multicolumn{2}{c}{compact, hybrid + card.\ SVIs + cutoff}\\",
        r"  \cmidrule{3-4}\cmidrule{6-7}\cmidrule{9-10}\cmidrule{12-13}",
        r"  grid & $k$ & solved & time & & solved & time & & solved & time & & solved & time\\",
        r"  \midrule",
    ]
    for grid, budget in sorted({(grid, budget) for grid, budget, _ in cells}):
        row = [f"${grid}\\times{grid}$", str(budget)]
        for position, (tag, _) in enumerate(methods):
            values = cells[grid, budget, tag]
            if len(values) != 5:
                raise ValueError(f"Incomplete SIW data for {grid}x{grid}, k={budget}, {tag}")
            row += ([""] if position else []) + [
                str(sum(value["Status"] == "OPTIMAL" for value in values)),
                fmt(gmean([method_time(value) for value in optimal_rows(values)]), 1),
            ]
        lines.append("  " + " & ".join(row) + r"\\")
    lines += [r"  \bottomrule", r"\end{tabular}"]
    write(TABLES / "tab_iw.tex", lines)


def write_figure(by_rule: dict[str, dict[str, dict[str, str]]]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # (color, linestyle, linewidth, zorder). The curves of uniform, top and
    # rooted_top almost coincide: uniform is drawn black, thicker and on top
    # so that it stays visible.
    styles = {
        "uniform": ("#000000", ":", 2.4, 5),
        "top_n1_tight": ("#E69F00", "--", 1.6, 3),
        "rooted_top": ("#56B4E9", "-.", 1.6, 4),
        "flow": ("#009E73", "--", 1.6, 3),
        "rooted_flow": ("#0072B2", "-", 1.6, 3),
    }
    figure, axis = plt.subplots(figsize=(6.0, 3.6))
    total_instances = max((len(by_rule[rule]) for rule, _ in RULES), default=0)
    if total_instances == 0:
        raise ValueError("Cannot draw a performance profile without instances")
    top = 0
    for rule, label in RULES:
        # Whole method time: model building, solution and penalty computation.
        times = sorted(method_time(row) for row in by_rule[rule].values()
                       if row["Status"] == "OPTIMAL")
        top = max(top, len(times))
        x = [0.01] + [max(value, 0.01) for value in times] + [TIME_LIMIT]
        y = [0] + [100 * count / total_instances for count in range(1, len(times) + 1)] + [
            100 * len(times) / total_instances
        ]
        color, linestyle, linewidth, zorder = styles[rule]
        axis.step(x, y, where="post", color=color, linestyle=linestyle,
                  linewidth=linewidth, zorder=zorder,
                  label=label.replace(r"\texttt", r"\mathtt"))
    axis.set_xscale("log")
    axis.set_xlim(0.01, TIME_LIMIT)
    axis.set_ylim(0, 100)
    axis.set_xlabel("time $t$ (s)")
    axis.set_ylabel("instances solved (%)")
    axis.grid(alpha=0.3, which="both", linewidth=0.4)
    axis.legend(loc="upper left", frameon=False, fontsize=9)
    figure.tight_layout()
    figure.savefig(FIGURES / "fig_e1_solved.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results", type=Path, default=ROOT / "results",
        help="directory containing primary_experiments/, extended_experiments/, svi/, and seed2/ outputs",
    )
    parser.add_argument(
        "--output", type=Path, default=ROOT / "results" / "paper_outputs",
        help="directory in which to write tables/ and figures/",
    )
    args = parser.parse_args()
    global TABLES, FIGURES
    TABLES = args.output / "tables"
    FIGURES = args.output / "figures"
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    rows = load_rows(args.results)
    by_rule = write_e1(rows)
    write_e2(args.results)
    write_e5(rows)
    write_e3(rows)
    write_iw(rows)
    write_figure(by_rule)
    print(f"Wrote tables and fig_e1_solved.pdf to {args.output}.")


if __name__ == "__main__":
    main()
