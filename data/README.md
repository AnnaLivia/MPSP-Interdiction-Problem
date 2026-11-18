# Benchmark data

This directory contains every input file needed to reproduce the
computational experiments of the paper.  It intentionally contains benchmark
inputs only: solver logs and result CSVs are regenerated under `results/` and
are ignored by Git.

```text
data/
├── instances/
│   ├── small/       108 small all-pairs instances
│   ├── scaling/     369 scaling instances (229 seed-1 and 140 seed-2)
│   └── iw_grid/     40 single-pair grid instances of Israeli and Wood (2002)
│       ├── index.csv
│       └── st_pairs.txt
└── pairs/           366 requested-pair files for the MPSP experiments
```

## Instance format

An instance is a plain-text directed graph.  Blank lines and lines starting
with `%` are ignored.  The first non-comment declaration gives the
interdiction budget; each subsequent row gives one arc:

```text
Budget B
tail head length [interdiction_cost]
```

Vertex labels are arbitrary integers.  Arc lengths are positive and an
omitted interdiction cost is interpreted as one.  Every benchmark instance
used in the paper satisfies the feasibility assumptions required by the
corresponding experiment.

## Requested-pair files

The files in `pairs/` and `instances/iw_grid/st_pairs.txt` contain one ordered
source--destination pair per line, using the original vertex labels:

```text
source destination
```

Comments beginning with `%` or `#`, blank lines, and repeated pairs are
accepted by `mpsp_solve`.  The exact pair files are referenced by the supplied
run lists; they should not be regenerated when reproducing the reported
results.

## Benchmark groups

- `small` is used for the exact coefficient comparison and the small-instance
  SVI/covering experiments.
- `scaling` is used for the five penalty rules, the destination-aware MPSP
  study, the SVI/covering comparison, and the second-seed robustness check.
- `iw_grid` reproduces the single-pair arc-destruction setting of Israeli and
  Wood (2002).  `index.csv` records each grid size, budget, seed, and reference
  objective.
