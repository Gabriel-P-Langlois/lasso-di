# lasso-di

MATLAB code for *A fast algorithm based on differential inclusions for solving the lasso problem exactly without homotopy* by Gabriel P. Langlois and Jérôme Darbon.

For a single parameter `t > 0`, Algorithm 1 solves the lasso problem

```math
\min_x \frac{1}{2}\lVert Ax-b\rVert_2^2 + t\lVert x\rVert_1.
```

At `t = 0`, the solver computes a basis pursuit solution by minimizing the one-norm of `x` subject to `A*x = b`. The solvers accept dense and sparse real double-precision matrices.

## Get started

Open the repository root in MATLAB. Run `install` once per session to add `src/` and `examples/` to the MATLAB path.

```matlab
install
A = [1 0 1; 0 1 1];
b = [3; 1];
[x,p] = lasso_di(A,b,1)   % x = [1; 0; 1], p = [-1; 0]
```

The primal solution `x` and dual solution `p` satisfy `A*x - b = t*p` up to numerical precision.

| Function | Use |
| --- | --- |
| [lasso_di](src/lasso_di.m) | Solve one problem at a given parameter. |
| [lasso_di_path](src/lasso_di_path.m) | Apply Algorithm 1 on a decreasing grid, reusing the previous dual solution and active set. |
| [lasso_di_homotopy](src/lasso_di_homotopy.m) | Compute the breakpoints with the experimental variant of Algorithm 2 described in Section 5. |

## Examples and tests

These commands use small problems and require neither the SPEAR datasets nor glmnet.

```matlab
example_lasso
example_regularization_path
example_basis_pursuit
assertSuccess(runtests('tests'))
```

## Reproduce Section 7

We ran the experiments in MATLAB R2025b on Apple silicon. The comparisons require Statistics and Machine Learning Toolbox for MATLAB’s `lasso` and a compatible glmnet MEX file. The repository includes the [ten SPEAR datasets](data/l1_testset_data/) and the Apple silicon build of glmnet.

From the repository root in MATLAB, run

```matlab
reproduce_results
```

This command runs the four accuracy experiments and five timing repetitions per dataset. It overwrites the saved MAT files, figures, and tables. Run times depend on the machine. The FISTA comparison uses warm starts, screening, adaptive gradient restart, and a full optimality check.

To inspect the saved results without rerunning the experiments, see the [accuracy figures](results/1_calibration/), [mean times in seconds](results/2_benchmarks/timings.csv), and [iteration counts](results/2_benchmarks/iterations.csv). The [benchmark notes](results/2_benchmarks/README) explain the columns and how to regenerate the plots and tables from the MAT files.

## Rebuild glmnet on Apple silicon

We recompiled the [glmnet MATLAB interface](https://github.com/junyangq/glmnet-matlab) and Fortran solver in double precision. The original Intel Mac binary converted Gaussian solver inputs to single precision. The included `glmnetMex.mexmaca64` targets Apple silicon. Other platforms require a compatible build.

With GNU Fortran and the Xcode Command Line Tools installed, run this command in a terminal from the repository root. Adjust the MATLAB path as needed.

```sh
bash external/build_glmnet_macos.sh /Applications/MATLAB_R2025b.app
```

The [build script](external/build_glmnet_macos.sh) adapts the gateway’s argument handling and vectorizes four dot products in the dense Gaussian solver (`elnet2`) using OpenMP SIMD. This can change the order of summation. The sparse solver uses the original code. The script works on temporary copies of the Fortran files.

## License

The [MIT License](LICENSE) applies to the original code and documentation in this repository. It does not cover the datasets or other third-party materials in [data/](data/). The bundled glmnet package and its MEX binary retain the [GNU General Public License, version 2](external/glmnet-matlab-master/LICENSE).
