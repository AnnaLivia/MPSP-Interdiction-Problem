# Code and computational experiments

The C++17 implementation uses the Gurobi C++ API and builds two executables:

- `apsp_solve` for all-pairs experiments;
- `mpsp_solve` for prescribed sets of requested pairs.

The implementation includes the compact formulation, the five all-pairs
penalty rules reported in the paper, destination-aware penalties, cardinality
supervalid inequalities, the Israeli--Wood covering decomposition, and the
exact enumeration checks used in the paper.

```text
code/
├── src/                 solver implementation
├── tests/               small exact-regression instances
├── experiments/         run, merge scripts, and run lists
├── CMakeLists.txt       build configuration and regression tests
└── build.sh             build and regression-test script
```

## Experiment batteries

Each line in a run list specifies one solver run. Paths are
relative to the repository root, and the time limit is set to 1,800 seconds.

| Run list | Runs | Experiments |
|---|---:|---|
| `primary_experiments.txt` | 2,287 | E1, E2, E3, E4, E5 |
| `extended_experiments.txt` | 976 | E3b, E3s, E3c, E5b |
| `svi.txt` | 1,210 | S3, S5, and the Israeli--Wood grids |
| `seed2.txt` | 700 | second-seed robustness check for E1 |

Build from the repository root:

```bash
GUROBI_HOME=/path/to/gurobi/linux64 bash code/build.sh
```

Run the primary battery with six concurrent solver processes and merge its
per-run files into a summary:

```bash
bash code/experiments/run.sh code/experiments/runlists/primary_experiments.txt 6
python3 code/experiments/merge.py primary_experiments
```

To run all paper experiments in sequence by battery:

```bash
bash code/experiments/run_all.sh 6
```

Runs can be stopped and resumed: completed per-run CSV files are skipped.
`run.sh` accepts an optional third argument to override the listed time limit
for exploratory runs. For reproducing the paper experiments, use the default
time limit. The script also accepts `MEM_GB`, `MEM_MAX`, `NODEFILE_DIR`,
`MEM_SLICE`, and `SLICE_MAX` for memory management; details are documented in
its header. Outputs are saved under `results/<run-list-name>/`.

For system requirements and example solver commands, see the repository
[README](../README.md). Benchmark file formats are described in
[`data/README.md`](../data/README.md).
