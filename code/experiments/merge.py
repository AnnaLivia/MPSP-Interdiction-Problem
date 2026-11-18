"""Merge the per-run CSVs of a battery and summarize compact vs Benders.

    python3 code/experiments/merge.py medium

Writes results/<name>/battery_<name>.csv (all runs) and
results/<name>/summary.md (one row per family, size, budget and big-M rule).
"""

import csv
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def gm(v):
    v = [max(x, 1e-3) for x in v]
    return math.exp(statistics.mean(math.log(x) for x in v)) if v else float("nan")


def main():
    name = sys.argv[1]
    out = ROOT / "results" / name
    rows = []
    for f in sorted((out / "runs").glob("*.csv")):
        rows += list(csv.DictReader(open(f)))
    if not rows:
        sys.exit(f"no runs in {out / 'runs'}")
    with open(out / f"battery_{name}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    def method(r):
        if r["Model"] in ("compact", "enumeration"):
            return r["Model"]
        tree = "-tree" if r.get("Cut Coefficients") == "tree" else ""
        return f"benders-{r['Separation']}{tree}"

    def family(inst):
        fam = inst.split("_")[0] + ("-cost" if "_cost" in inst else "")
        m = re.search(r"_n(\d+)_|_(\d+)x(\d+)_", inst)
        size = int(m.group(1)) if m.group(1) else int(m.group(2)) * int(m.group(3))
        return fam, size

    methods = sorted({method(r) for r in rows}, key=lambda x: (x != "compact", x))
    groups = defaultdict(lambda: defaultdict(list))
    for r in rows:
        groups[family(r["Instance"]) + (r["Big-M"],)][method(r)].append(r)

    lines = [f"# Battery {name}", "",
             f"{len(rows)} runs. Per method: solved/total and geometric mean of the total time (s) over "
             "the runs of the row (unsolved runs count with the time limit; runs whose big-M was too "
             "expensive are excluded). Last column: number of instances on which each method is the "
             "fastest among those that solved it.", "",
             "| family | n0 | big-M | n | " + " | ".join(methods) + " | fastest (" + " / ".join(methods) + ") |",
             "|---|--:|---|--:|" + "--:|" * len(methods) + "--:|"]
    for key in sorted(groups):
        fam, size, rule = key
        by = groups[key]
        cells = []
        for mt in methods:
            rs = [r for r in by.get(mt, []) if r["Status"] != "BIG_M_SKIPPED"]
            ok = sum(r["Status"] == "OPTIMAL" for r in rs)
            t = gm([float(r["Total Time"] or 0) for r in rs])
            cells.append(f"{ok}/{len(rs)} {t:.1f}s" if rs else "skipped")
        best = defaultdict(int)
        per_inst = defaultdict(dict)
        for mt in methods:
            for r in by.get(mt, []):
                if r["Status"] == "OPTIMAL":
                    per_inst[r["Instance"]][mt] = float(r["Total Time"] or 0)
        for times in per_inst.values():
            best[min(times, key=times.get)] += 1
        n = statistics.mean(int(r["n"]) for rs in by.values() for r in rs)
        lines.append(f"| {fam} | {size} | {rule} | {n:.0f} | " + " | ".join(cells) + " | "
                     + " / ".join(str(best[mt]) for mt in methods) + " |")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nWritten: {out / f'battery_{name}.csv'} and {out / 'summary.md'}")


if __name__ == "__main__":
    main()
