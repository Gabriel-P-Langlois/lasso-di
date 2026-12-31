# MATLAB solver reference

Run `install` from the repository root. For the [lasso and basis pursuit problems](../README.md#lasso-and-basis-pursuit), supply an `m`-by-`n` matrix `A` and a column `b` of length `m`. Use real, finite, double-precision entries. The solvers accept dense and sparse matrices. For sparse `A`, they store the primal solutions in sparse form.

## One parameter

```matlab
[x,p,info] = lasso_di(A,b,t)
[x,p,info] = lasso_di(A,b,t,p0,tol)
```

Use [`lasso_di`](../src/lasso_di.m) for [lasso](../examples/example_lasso.m) at a scalar `t > 0` or [basis pursuit](../examples/example_basis_pursuit.m) at `t = 0`. The primal column `x` has length `n` and the dual column `p` has length `m`. They satisfy `A*x - b = t*p` up to numerical error.

## A prescribed grid

```matlab
[X,P,info] = lasso_di_path(A,b,t)
[X,P,info] = lasso_di_path(A,b,t,p0,tol)
```

Pass [`lasso_di_path`](../src/lasso_di_path.m) a strictly decreasing vector of nonnegative parameters. Include zero as the last entry to solve basis pursuit. At each `t(i)`, the solver returns the primal and dual columns `X(:,i)` and `P(:,i)` and records the work in `info(i)`. Each subsequent solve reuses the previous dual point and the signed support that remains active.

## Path breakpoints

```matlab
[X,P,t,info] = lasso_di_homotopy(A,b)
[X,P,t,info] = lasso_di_homotopy(A,b,maxPoints,tol)
```

For nonzero `b` in the range of `A`, [`lasso_di_homotopy`](../src/lasso_di_homotopy.m) computes the breakpoints. The row vector `t` decreases from `norm(A.'*b,Inf)` to zero. The columns `X(:,i)` and `P(:,i)` correspond to `t(i)`. The [regularization path example](../examples/example_regularization_path.m) compares these breakpoints with a prescribed grid.

## Optional arguments

| Argument | Default | Meaning |
| --- | --- | --- |
| `p0` | `-b/norm(A.'*b,Inf)` if the denominator is positive, otherwise a zero column | Initial dual point for `lasso_di` and `lasso_di_path`. Supply a column of length `m` satisfying `norm(A.'*p0,Inf) <= 1`. |
| `maxPoints` | `10*m` | Maximum number of homotopy points, including both endpoints. Supply an integer of at least 2. The solver raises `lasso_di:PointLimit` if it reaches the limit before reaching zero. |
| `tol` | `1e-8` | Boundary tolerance for all three solvers. Choose `0 < tol < 1`. Column `j` belongs to the equicorrelation set when `abs(A(:,j).'*p) >= 1-tol`. |

To specify `tol` and keep the default starting point or point limit, pass `[]` for `p0` or `maxPoints`. For example, `lasso_di(A,b,t,[],1e-10)` uses the default dual point.

## Work counts

For `lasso_di`, the structure `info` describes one solve. For `lasso_di_path`, each `info(i)` describes one grid point. For `lasso_di_homotopy`, the structure `info` gives totals over the entire path. All three solvers use Meyer’s algorithm for the nonnegative least squares (NNLS) subproblems.

| Field | What it counts |
| --- | --- |
| `nnls` | Calls to the nonnegative least squares solver |
| `lsq` | Least-squares solves within Meyer’s algorithm |
| `insertions` | Columns added to the working set, excluding reused columns |
| `deletions` | Columns removed by Meyer’s algorithm, including those dropped because their coefficients vanish |

Algorithm 1 also reports `initial`, the size of the working set at the start of the first NNLS call, and `updates`, the number of outer updates. Each solve makes `updates + 1` NNLS calls.

## Infeasible basis pursuit

If `A*x = b` is infeasible, request the third output of `lasso_di` or `lasso_di_path` to obtain a certificate. The certificate is a direction `d` for which `A.'*d` is zero up to numerical tolerance and `b.'*d < 0`.

- With `[x,p,info] = lasso_di(A,b,0)`, the solver returns empty `x` and `p` and stores `d` in `info.certificate`.
- With a grid ending at zero, `lasso_di_path` keeps the columns for positive parameters, omits the final solution column from both `X` and `P`, and stores `d` in `info(end).certificate`.

The certificate field is empty at feasible points. If you omit the third output, either solver raises `lasso_di:Infeasible` when it detects infeasibility.
