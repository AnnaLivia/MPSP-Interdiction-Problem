# Multiple-Pairs Shortest-Path Interdiction

This repository contains the **C++ source code, benchmark instances,
requested-pair files, and reproducibility scripts** used in the paper:

> A. L. Croella, F. Furini, S. Martin, M. Schmidt, and J. Thürauf,
> *An Effective MILP Formulation for the Multiple-Pairs Shortest-Path
> Interdiction Problem via Strengthened Penalties*, manuscript under review.

---

## 🧩 Overview

In the Multiple-Pairs Shortest-Path Interdiction Problem (MPSP), a leader
removes arcs of a directed graph within an interdiction budget in order to
maximize the sum of the shortest-path distances of a prescribed set of
origin--destination pairs.  The all-pairs problem is the special case in
which every ordered pair of distinct vertices is requested.

The repository provides everything needed to reproduce the experiments in the
paper: the compact MILP formulation, strengthened penalty rules, the
destination-aware rules, the supervalid inequalities, and the adapted covering
decomposition of Israeli and Wood (2002).

```text
.
├── code/
│   ├── src/                 C++17 solver implementation
│   ├── tests/               exact regression tests
│   ├── experiments/         build/run/merge scripts and paper run lists
│   ├── generate_paper_outputs.py
│   │                        paper-table and performance-profile generator
│   └── README.md            code layout and experiment notes
├── data/
│   ├── instances/           small, scaling, and Israeli--Wood grids
│   ├── pairs/               requested-pair files for MPSP experiments
│   └── README.md            benchmark description and file formats
└── README.md
```

The benchmark instances and pair files are described in
[`data/README.md`](data/README.md).

<br>

## 🛠️ Installation

The solver requires a C++17 compiler, CMake, and a licensed installation of
[Gurobi](https://www.gurobi.com/).  The plotting script additionally requires
Python 3.10 or later and Matplotlib.  The supplied execution scripts target a
Unix shell (Linux, macOS, or WSL on Windows).

### Ubuntu / Debian instructions

1. Install Gurobi and activate a valid license.
2. Install the system tools:

   ```bash
   sudo apt-get update
   sudo apt-get install cmake g++ python3 python3-pip
   ```

3. Install the Python dependency used to create the performance profile:

   ```bash
   python3 -m pip install -r code/requirements.txt
   ```

4. Build the solver and run the regression tests:

   ```bash
   GUROBI_HOME=/path/to/gurobi/linux64 bash code/experiments/build.sh
   ```

`GUROBI_HOME` must name the Gurobi installation directory containing `include/`
and `lib/`.  The code has been developed with Gurobi 13.0; Gurobi 11 or newer
is required by the CMake configuration.

<br>

## ⚙️ Configuration

The supplied run lists use the paper settings: one Gurobi thread per solver
run and a time limit of 1,800 seconds.  The second positional argument of
`run.sh` is the number of concurrent solver processes.  Choose it according to
the physical cores and available memory of the machine.

The execution scripts record the machine configuration, the Git revision when
available, one CSV per run, solver logs, and merged summaries under
`results/<battery>/`.

<br>

## ▶️ Usage

After building, an all-pairs compact-formulation run can be launched as:

```bash
code/build/apsp_solve data/instances/small/paper_fig1_b1.txt \
  --model compact --big-m rooted_flow --time-limit 1800 --threads 1
```

For a prescribed set of pairs, use `mpsp_solve` and a pair file:

```bash
code/build/mpsp_solve data/instances/scaling/er_n20_L1_unit_s1_b3.txt \
  --pairs data/pairs/er_n20_L1_unit_s1_b3__r5_d1.txt \
  --model compact --big-m dflow --time-limit 1800 --threads 1
```

Run `code/build/apsp_solve --help` or `code/build/mpsp_solve --help` for the
full command-line interface.

<br>

## 📊 Reproducing the paper experiments

The paper batteries comprise 5,173 solver runs.  They are divided into four
restartable run lists so that each completed run can be retained if a long
campaign is interrupted:

```bash
bash code/experiments/run.sh code/experiments/runlists/primary_experiments.txt 6
bash code/experiments/run.sh code/experiments/runlists/extended_experiments.txt 6
bash code/experiments/run.sh code/experiments/runlists/svi.txt 6
bash code/experiments/run.sh code/experiments/runlists/seed2.txt 6
```

Alternatively, run the four batteries in sequence:

```bash
bash code/experiments/run_all.sh 6
```

When all batteries are complete, the analysis script creates the tables and
the scaling performance profile used in the paper:

```bash
python3 code/generate_paper_outputs.py \
  --results results --output results/paper_outputs
```

See [`code/README.md`](code/README.md) for the exact
mapping between run lists and paper experiments, output conventions, and
memory-control options.

<br>

## 📚 Related work

The covering decomposition included in the experiments adapts the method of:

> R. Israeli and R. K. Wood, [*Shortest-path network interdiction* (PDF)](https://onlinelibrary.wiley.com/doi/pdf/10.1002/net.10039),
> Networks 40(2), 2002.

<br>

## ✍️ How to cite

If you use this implementation or the benchmark data, please cite:

```bibtex
@misc{croella2026mpsp,
  author = {Anna Livia Croella and Fabio Furini and S{\'e}bastien Martin and
            Martin Schmidt and Johannes Th{\"u}rauf},
  title = {An Effective {MILP} Formulation for the Multiple-Pairs
           Shortest-Path Interdiction Problem via Strengthened Penalties},
  year = {2026},
  note = {Manuscript under review}
}
```
