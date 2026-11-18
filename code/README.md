# Code and experiment scripts

The C++17 implementation uses the Gurobi C++ API.  It builds two executables:

- `apsp_solve`, used for all-pairs experiments;
- `mpsp_solve`, used when an explicit requested-pair file is supplied.

```text
code/
├── CMakeLists.txt       CMake build and regression tests
├── src/                 solver implementation
├── tests/               small exact-regression instances
├── experiments/         build, execution, merge scripts, and paper run lists
├── analysis/            paper-table and figure generator
└── requirements.txt     Python dependency for the figure generator
```

The implementation contains the compact formulation, the five all-pairs
penalty rules, destination-aware penalties, cardinality supervalid
inequalities, the Israeli--Wood covering decomposition, and the exact
enumeration checks used in the paper.

Build and test from the repository root:

```bash
GUROBI_HOME=/path/to/gurobi/linux64 bash code/experiments/build.sh
```

See the repository [README](../README.md) for system requirements and the
commands that reproduce the complete computational study.
