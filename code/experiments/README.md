# Reproducing the experiment batteries

Every line in `runlists/*.txt` is one solver run.  The paths are relative to
the repository root and the solver limit is already set to the paper value of
1,800 seconds.

| Run list | Runs | Paper experiments |
|---|---:|---|
| `night1.txt` | 2,287 | E1, E2, E3, E4, E5 |
| `night2.txt` | 976 | E3b, E3s, E3c, E5b |
| `svi.txt` | 1,210 | S3, S5, and the Israeli--Wood grids |
| `seed2.txt` | 700 | second-seed robustness check for E1 |

Build first:

```bash
GUROBI_HOME=/path/to/gurobi/linux64 bash code/experiments/build.sh
```

Run one battery with six concurrent solver processes:

```bash
bash code/experiments/run.sh code/experiments/runlists/night1.txt 6
python3 code/experiments/merge.py night1
```

To reproduce all 5,173 runs sequentially by battery:

```bash
bash code/experiments/run_all.sh 6
```

`run.sh` is restartable: a completed per-run CSV in `results/<battery>/runs/`
is skipped.  Its optional third argument overrides the 1,800-second limit for
an exploratory rerun; do not use it when reproducing the paper.  It also
accepts the memory-control environment variables `MEM_GB`, `MEM_MAX`,
`NODEFILE_DIR`, `MEM_SLICE`, and `SLICE_MAX` documented in the script header.

After all four batteries are complete, `run_all.sh` creates merged CSVs and
invokes `code/analysis/generate_paper_outputs.py`.  Its paper-facing tables
(including the E2 coefficient comparison from `night1/dump/`) and performance
profile are written to `results/paper_outputs/`.
