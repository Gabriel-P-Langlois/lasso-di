<h1 align="center"><img src="docs/lasso-di_logo.svg" width="280" alt="Lasso-DI"></h1>
<p align="center">Solving the lasso problem exactly and efficiently without homotopy</p>

<p align="center">
  <a href="https://arxiv.org/abs/2507.05562"><img src="https://img.shields.io/badge/arXiv-2507.05562-1171BE" alt="arXiv: 2507.05562"></a>
  <a href="https://doi.org/10.48550/arXiv.2507.05562"><img src="https://img.shields.io/badge/DOI-10.48550%2FarXiv.2507.05562-1171BE" alt="DOI: 10.48550/arXiv.2507.05562"></a>
  <a href="#get-started"><img src="https://img.shields.io/badge/MATLAB-R2025b-DD5400" alt="Tested with MATLAB R2025b"></a>
  <a href="#license"><img src="https://img.shields.io/badge/License-MIT-DD5400" alt="License: MIT"></a>
</p>

MATLAB code for *A fast algorithm based on differential inclusions for solving the lasso problem exactly without homotopy* by Gabriel P. Langlois and Jérôme Darbon.

[Paper](https://arxiv.org/abs/2507.05562) · [Installation](#get-started) · [Examples](#examples-and-tests) · [Solvers](#solvers) · [Numerical experiments](#numerical-experiments-section-6) · [Figures and tables](#figures-and-tables) · [Citation](#citation)

## Get started

In MATLAB, open the repository root and run `install` once per session to add `src/` and `examples/` to the MATLAB path. Supply `A` and the column vector `b` in real double precision. The matrix can be dense or sparse. The solvers and examples require neither the SPEAR datasets nor glmnet.

```matlab
install
A = [1 0 1; 0 1 1];
b = [3; 1];
[x,p] = lasso_di(A,b,1)   % x = [1; 0; 1], p = [-1; 0]
```

The solver returns a primal solution `x` and a dual solution `p`.

### Lasso and basis pursuit

Let $A$ be a real $m \times n$ matrix with $m \leq n$ and let $b \in \mathbb{R}^m$. For each fixed $t>0$, Algorithm 1 computes a primal-dual solution pair for the lasso problem

```math
\min_{x \in \mathbb{R}^n} \left\{\lVert x\rVert_1 + \frac{1}{2t}\lVert Ax-b\rVert_2^2\right\}.
```

At $t=0$, we replace the quadratic term by the constraint $Ax=b$ and solve the basis pursuit problem

```math
\min_{x \in \mathbb{R}^n} \lVert x\rVert_1 \quad \text{subject to} \quad Ax=b.
```

If $b$ lies outside the range of $A$, Algorithm 1 returns a certificate of infeasibility.

For both problems, the optimality conditions are

```math
Ax-b = tp, \qquad -A^\top p \in \partial\lVert\cdot\rVert_1(x).
```

In this example, `A*x - b` equals `p` since $t=1$, and `-A'*p` equals `[1; 0; 1]`, a subgradient of the one-norm at `x`.

For basis pursuit, use `[x,p,info] = lasso_di(A,b,0)`. If the problem is infeasible, `x` and `p` are empty and `info.certificate` contains the certificate. If you omit `info`, the solver reports infeasibility by raising an error.

### Solvers

| Function | Use | Examples |
| --- | --- | --- |
| [lasso_di](src/lasso_di.m) | Apply Algorithm 1 at a fixed $t \geq 0$. | [Lasso](examples/example_lasso.m) and [basis pursuit](examples/example_basis_pursuit.m) |
| [lasso_di_path](src/lasso_di_path.m) | Apply Algorithm 1 on a strictly decreasing grid of nonnegative parameters. Reuse the preceding dual solution and the signed support that remains active. | [Prescribed grid](examples/example_regularization_path.m) |
| [lasso_di_homotopy](src/lasso_di_homotopy.m) | Compute the breakpoints of a solution path for nonzero $b$ in the range of $A$. | [Path breakpoints](examples/example_regularization_path.m) |

The [solver reference](docs/solvers.md) describes the optional arguments, default tolerances, work counts, and infeasibility certificates.

The homotopy solver implements the variant discussed after Algorithm 2 in Section 5. It uses Meyer’s algorithm for each nonnegative least squares (NNLS) subproblem. When several minimizers exist, the solver accepts the one returned by Meyer’s algorithm without requiring it to have the smallest Euclidean norm.

## Examples and tests

These commands use small problems and require neither the SPEAR datasets nor glmnet.

```matlab
example_lasso
example_regularization_path
example_basis_pursuit
assertSuccess(runtests('tests'))
```

## Repository structure

```text
lasso-di/
├── install.m              Add the solvers and examples to the MATLAB path
├── src/                   Lasso and basis pursuit solvers
│   ├── private/           Shared solver routines
│   ├── fista/             FISTA and screening
│   └── utils/             Dual objective evaluation
├── examples/              Small MATLAB examples
├── tests/                 MATLAB unit tests
├── docs/                  Solver reference and glmnet build instructions
├── data/l1_testset_data/  Ten SPEAR datasets
├── external/              glmnet and its build script
├── reproduce_results.m    Run the Section 6 experiments
└── results/
    ├── 1_accuracy/        Accuracy experiments and saved results
    ├── 2_benchmarks/      Timing experiments and iteration counts
    └── figures/           MATLAB figures and PDFs
```

## Numerical experiments (Section 6)

We compare Algorithm 1 with glmnet, FISTA, and, for dense matrices, MATLAB’s `lasso`.

### Figures and tables

The [accuracy figures](results/figures/) compare the solvers at the positive breakpoints computed by `lasso_di_homotopy` for SPEAR datasets 548 (dense) and 474 (sparse). We report relative errors in the dual objective value and the dual solution, using Algorithm 1 as the reference. For the dual solution, we use the infinity norm.

The bottom row of Figure 1 shows the number of nonzero coefficients near the end of the regularization path for dataset 548. The regularization parameter decreases from left to right in each panel.

| First run | Tighter tolerances |
| :---: | :---: |
| [![Dataset 548. At small parameter values, glmnet returns more nonzero coefficients than the other solvers.](docs/fig3_dense_spear548_1_2.png)](results/figures/manuscript/fig3_dense_spear548_1_2.pdf) | [![Dataset 548. With tighter tolerances, the four solvers give similar counts of nonzero coefficients.](docs/fig3_dense_spear548_2_2.png)](results/figures/manuscript/fig3_dense_spear548_2_2.pdf) |
| glmnet, MATLAB `lasso`, and FISTA at $10^{-4}$ | glmnet at $10^{-13}$, MATLAB `lasso` and FISTA at $10^{-8}$ |

The [timing table](results/2_benchmarks/timings.csv) reports mean times in seconds over five runs on each of the [ten SPEAR datasets](data/l1_testset_data/). We use 512 logarithmically spaced positive parameters for dense matrices and 1,024 for sparse matrices. Algorithm 1 also solves basis pursuit at the end of each path and in a separate direct run. The [Algorithm 1 iteration counts](results/2_benchmarks/iterations.csv) describe one path and one direct run per dataset.

The [benchmark notes](results/2_benchmarks/README) explain the columns and how to regenerate the figures and tables from the saved MAT files.

### Run the experiments

We obtained the results with MATLAB R2025b on macOS (Apple silicon). The comparisons require Statistics and Machine Learning Toolbox for MATLAB’s `lasso` (dense datasets) and a compatible glmnet MEX file. The repository includes the Apple silicon build and [instructions for rebuilding it](docs/glmnet.md).

From the repository root in MATLAB, run

```matlab
reproduce_results
run('results/figures/prepare_manuscript_figures.m')
```

`reproduce_results` runs the four accuracy experiments (two tolerance settings per dataset) and the timing experiments. It overwrites the saved MAT files, figures, and tables. Run times depend on the machine.

The second command exports the twelve panels of Figures 1 and 2 as vector PDFs at manuscript size in `results/figures/manuscript/`. To use the saved `.fig` files without rerunning the experiments, run just the second command.

FISTA uses warm starts, screening, and adaptive gradient restart. A small relative change in the residual triggers an optimality check. Before declaring convergence, FISTA also checks dual feasibility for the columns excluded by screening.

## Citation

If you use this code, please cite our paper.

Gabriel P. Langlois and Jérôme Darbon. *A fast algorithm based on differential inclusions for solving the lasso problem exactly without homotopy*. [arXiv:2507.05562](https://arxiv.org/abs/2507.05562), 2025. [https://doi.org/10.48550/arXiv.2507.05562](https://doi.org/10.48550/arXiv.2507.05562)

```bibtex
@misc{LangloisDarbon2025Lasso,
  author        = {Langlois, Gabriel P. and Darbon, J{\'e}r{\^o}me},
  title         = {A fast algorithm based on differential inclusions
                   for solving the lasso problem exactly without homotopy},
  year          = {2025},
  eprint        = {2507.05562},
  archivePrefix = {arXiv},
  primaryClass  = {math.OC},
  doi           = {10.48550/arXiv.2507.05562}
}
```

## License

The [MIT License](LICENSE) applies to the original code and documentation in this repository. It does not cover the datasets or other third-party materials in [data/](data/). The bundled glmnet package and its MEX binary retain the [GNU General Public License, version 2](external/glmnet-matlab-master/LICENSE).
