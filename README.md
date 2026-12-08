# TGA MATLAB experiments

Copyright Satchel Lefebvre, Tufts University.

MATLAB implementations and experiments for two-grid acceleration (TGA),
Anderson acceleration, and nonlinear GMRES methods applied to linear systems.
The code accompanies the paper
[A Unified Two-Grid Framework for Anderson Acceleration and Nonlinear GMRES](https://arxiv.org/abs/2609.13091)
by J. Adler, Y. He, X. Hu, and S. Lefebvre.
A Python version is in development.

## Contents

The MATLAB package is in [`matlab_version/`](matlab_version/):

- `Accelerators/`: TGA and other acceleration methods.
- `Functions/`: the `tga_helpers`, `residuals`, `tables`, `smoothers`, and
  `matrix_builders` packages and other shared helpers.
- `Experiments/`: scripts used in numerical experiments.
- `tests/`: MATLAB regression tests.

Saved figures and MAT data are not included in this folder. Experiments that
rely on these files may need their data restored or regenerated.

## Setup and example

Run [TGA_demo.m](matlab_version/TGA_demo.m) for a step-by-step example with a
convergence plot. The script sets up the package paths automatically.

From the `matlab_version` directory in MATLAB, add the core directories to
the path:

```matlab
addpath('Accelerators', 'Functions')
```

The `Functions` path also makes the smoother and matrix-builder packages
available. Call their functions with qualified names:

```matlab
A = matrix_builders.Laplace_2D(4);
```

Alternatively, import a package in the script or function that uses it:

```matlab
import matrix_builders.*
A = Laplace_2D(4);
```

`matrix_builders.Convection_Diffusion` is the original one-dimensional
operator. `matrix_builders.Convection_Diffusion_2D(N, eta)` extends its
first-order upwind stencil to an N-by-N interior grid with velocity (0, 1)
and scales the matrix by h^2, where h = 1/(N+1).

For example, solve a small system using TGA with Anderson acceleration and one
pre-smoothing step:

```matlab
A = eye(2);
b = ones(2, 1);
x0 = zeros(2, 1);
q = @(x) x + 0.5 * (b - A * x);

[X, r_his, r_norm, its, run_time, method] = ...
    TGA(x0, A, 1, b, 1, q, 1e-8, 20, 'AA', 1, 0, 0);
x = X(:, end);
```

`X` and `r_his` contain iterate and residual histories, respectively;
`r_norm` contains their residual norms. `its` is the index of the final
history column, so the number of updates is `its - 1`. `run_time` is in
seconds, and `method` is the method label. The stopping tolerance is relative
to the initial residual norm.

TGA reports divergence and stops if a later residual norm is non-finite or
exceeds ten times its initial value. A non-finite initial residual is an error;
otherwise, `max_its` limits the number of history columns.

TGA accepts the named methods `'TGA'`, `'AA'`, `'AAr'`, `'AAf'`, `'NGMRES'`,
and `'NGMRESf'`; the default is `'AA'`. The `'TGA'` method uses iterate
differences and the preconditioned current residual, adding the presmoothed
residual when pre-smoothing is enabled. Its restriction is `P'*A'`. When
`m=0`, all methods skip coarse correction and apply only the requested
smoothing steps. The former plus option is no longer available.

The function handle `q` should implement the intended smoothing step; for
the formulation using `B`, this is `q(x) = x + B*(b-A*x)`. TGA retains its
existing QR basis construction, which can add directions outside the intended
span when basis columns are dependent.

`AndersonAcc` also accepts an optional final mode argument: `'standard'`
(the default), `'r'` for AAr, or `'f'` for AAf. Its residual history uses
`A*x - b`.

`NGMRES` uses relative linear-residual stopping in both modes. Its optional
ninth argument selects `'r'` (the default) or `'f'` for the fixed-point
residual `x-q(x)`. Its fourth output gives the fixed-point residual norms.
For example, select the fixed-point mode with
`NGMRES(x0, A, b, m, q, tol, max_its, 0, 'f')`.

`GMRES(x0, A, b, tol, max_its, restart)` returns the iterate history, the
`b-A*x` residual history, and its norms. It stops relative to the initial
residual, or after `max_its` updates. The optional `restart` limits the
Krylov dimension and defaults to the system dimension. If the Krylov basis
breaks down before convergence, GMRES warns and returns its history so far.

## Paper experiments

`Experiments/Paper_Results` contains separate scripts for the Poisson
equivalence plot and each of the four iteration tables. Run an `experiment.m`
script directly; it adds the required paths. The table scripts use one
`rng(215)` trial per grid size, the six TGA formulations, and at most
5,000 updates. They display update counts and retain relative residuals and
convergence flags in `results`; a nonconverged count is `NaN`.

The 2D convection experiments use the upwind stencil described above.
The paper does not specify the exact convection assembly or random seed, so
these scripts do not guarantee reproduction of its historical counts.

## Tests

From the `matlab_version` directory:

```matlab
addpath('Accelerators', 'Functions')
results = runtests('tests');
assertSuccess(results)
```

The regression tests and the `exp1.m` comparison have been run using MATLAB
R2025b. Other versions and experiment scripts have not been verified.

## License

This project is licensed under the [MIT License](LICENSE).
