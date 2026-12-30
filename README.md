# Adaptive MGRIT Coarse Presolve

Reproducibility material for **A Coarse Presolve Strategy for Adaptive Time Grid Construction in Multigrid Reduction in Time**, by Imre Fekete, Ferenc Izsák, and Vendel P. Kupás.

The proposed strategy constructs a nonuniform time grid using a loose sequential adaptive presolve, a common refinement factor, and harmonic cubic Hermite interpolation. The resulting fixed grid and interpolated initial solution are passed to a standard MGRIT solve. This repository provides the C implementations, Komondor SLURM scripts, committed numerical data, and plotting code used for the manuscript.

## Contents and experiments

- `xbraid/`: XBraid Git submodule, pinned to a specific commit.
- `experiments/ode/`: time-grid behavior and tolerance-response experiments (Figures 6–13).
- `experiments/pde/performance_analysis/`: performance measurements for linear and nonlinear heat equations using implicit Euler (IE) and a two-stage SDIRK method (Figures 14–18 and Table 2).
- `experiments/pde/solution_analysis/`: final time-grid sizes and terminal RMS accuracy comparisons, including reference solutions (Tables 3–4).
- `plotting/`: `figures.ipynb`, `plot_functions.py`, and generated PDFs in `figures/`.
- `Makefile`: top-level build interface.

| Manuscript material | Experiment directory (under `experiments/`) |
| --- | --- |
| Figure 6: final-step treatment | `ode/stepsize_analysis/terminal_step_treatment/` |
| Figure 7: refinement step sizes | `ode/stepsize_analysis/refinement_comparison/` |
| Figure 8: refinement error scaling | `ode/error_scaling/refinement_comparison/` |
| Figure 9: controller step sizes | `ode/stepsize_analysis/controller_comparison/` |
| Figure 10: controller error scaling | `ode/error_scaling/controller_comparison/` |
| Figure 11: uniform versus Hermite refinement | `ode/stepsize_analysis/grid_refinement_comparison/` |
| Figure 12: step-ratio geometry | `ode/stepsize_analysis/step_ratio_geometry/` |
| Figure 13: presolve tolerance sensitivity | `ode/presolve_tolerance_sensitivity/` |
| Figures 14–18 and Table 2: PDE performance | `pde/performance_analysis/heatlin_IE/`, `heatlin_SDIRK/`, `heatnonlin_IE/`, `heatnonlin_SDIRK/` |
| Tables 3–4: PDE time-grid sizes and errors | `pde/solution_analysis/` |

Figures 2–4 revisit results from [the authors' earlier work](https://github.com/kvendel/Computational-stability-in-adaptive-parallel-in-time-Runge-Kutta-methods). Figure 5 illustrates analytical properties of the Hermite refinement. The new numerical experiments are associated with Figures 6–18.

Experiment directories contain the applicable `src/`, `scripts/`, and `results/` directories, along with local Makefiles. Reference data are stored in `exact_sols/` or `reference_solutions/` where applicable. The PDE performance results are separated into `original/`, `article/`, and `hermite_harmonic/` strategies.

## Clone

```bash
git clone --recurse-submodules https://github.com/kvendel/adaptive-mgrit-coarse-presolve.git
cd adaptive-mgrit-coarse-presolve
```

For an existing clone without submodules:

```bash
git submodule update --init --recursive
```

The pinned XBraid commit can be displayed using `git -C xbraid rev-parse HEAD`.

## Requirements

For compilation and HPC runs: a C compiler, MPI, GNU Make, XBraid (the included submodule), and SLURM for the supplied Komondor scripts. The original runs used Komondor's Cray programming environment with the `cc` compiler wrapper.

For figures: Python 3, Jupyter Notebook, NumPy, and Matplotlib. If `plotting/requirements.txt` is included, install the listed packages with:

```bash
python -m pip install -r plotting/requirements.txt
```

## Build

From the repository root:

```bash
make                    # XBraid library and all experiment programs
make xbraid             # XBraid library only
make experiments/ode/error_scaling/refinement_comparison  # one experiment
make list               # list experiment sources
make clean-experiments  # remove experiment executables
make clean-xbraid       # clean the XBraid library
make clean              # both clean operations
```

The top-level Makefile builds `xbraid/braid/libbraid.a` before dependent programs, without building XBraid examples. Its compiler variables can be overridden, for example:

```bash
make CC=gcc MPICC=mpicc MPICXX=mpicxx
```

Experiment Makefiles must use the correct relative `XBRAID_DIR` path and provide the `list` and `clean` targets expected by the top-level Makefile. Compiled executables are placed in each experiment's `src/` directory.

## Run on Komondor

The programs use relative paths for their output, so submit jobs **with the experiment directory as the working directory**. For example, from the repository root:

```bash
cd experiments/ode/error_scaling/refinement_comparison
sbatch scripts/lin_IE.sh
```

Alternatively, from the repository root without changing directories:

```bash
sbatch --chdir="$PWD/experiments/ode/error_scaling/refinement_comparison" \
  experiments/ode/error_scaling/refinement_comparison/scripts/lin_IE.sh
```

The Figure 8 experiment also has scripts `lin_BS.sh`, `LV_IE.sh`, `LV_BS.sh`, `vdp_IE.sh`, and `vdp_BS.sh`. The Figure 10 error-scaling experiment uses `prop.sh`. For other experiments, select the appropriate existing file in the local `scripts/` directory.

The SLURM account, partition, resources, modules, and execution settings may need adjustment on other systems. Wall-clock timings depend on the machine, MPI configuration, process placement, and system load.

## Numerical results

The committed `results/` files are intended to support figure and table reproduction without repeating the full HPC runs. The PDE performance comparisons cover the original refinement factor, the modified factor, and the proposed harmonic Hermite construction. Reported total costs for the proposed method include sequential presolve, grid preparation and distribution, initialization, and MGRIT correction. Timing plots use medians of repeated measurements as implemented in `plotting/plot_functions.py`.

The PDE solution analysis reports final time-grid sizes (Table 3) and terminal RMS errors at `T = 5` against independently computed numerical reference solutions (Table 4). The reference solutions and table-processing outputs are distinct from the performance timing results.

## Regenerate figures

```bash
cd plotting
jupyter notebook figures.ipynb
```

Run the relevant notebook cells. The plotting functions load committed data through paths relative to `plotting/` and save PDFs in `plotting/figures/`. No Komondor access is required to plot committed results.

The manuscript tables require their corresponding numerical result files and table-processing routines; the figure notebook is not presented as a complete table-generation workflow.

## Third-party software

XBraid is maintained separately and is included as a Git submodule. Its own license terms apply; consult the license information under `xbraid/`.
