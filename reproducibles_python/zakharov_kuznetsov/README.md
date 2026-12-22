# HDG method for the Zakharov--Kuznetsov equation

This directory contains the numerical experiments of the manuscript

> M. Dwivedi and A. Rupp,
> *Convergence of HDG approximations for the Zakharov--Kuznetsov equation*.

The two-dimensional Zakharov--Kuznetsov (ZK) equation

    u_t + u_xxx + u_xyy + u u_x = 0

is discretized by the hybridizable discontinuous Galerkin (HDG) method of the manuscript on
uniform meshes of rectangles: tensor product polynomials of degree `k` for `u`, `p = u_xx`,
`q = u_x`, `r = u_xy`, `s = u_y`, the numerical trace of `u` on all faces and the traces of `q`
and `s` on the vertical faces as global unknowns. Three examples are computed:

| example    | domain          | boundary conditions          | final time | exact solution                           |
|------------|-----------------|------------------------------|------------|------------------------------------------|
| `cnoidal`  | `(-pi, pi)^2`   | periodic                     | `T = 1`    | traveling wave `45 kappa^2 cn^2(kappa (x + 2y - ct) \| 3/4)` |
| `solitons` | `(-10, 10)^2`   | data of the exact solution   | `T = 2`    | two oblique line solitons, collision at `t = 1` |
| `rough`    | `(-10, 10)^2`   | homogeneous (`rough_periodic`: periodic) | `T = 1` | unknown; datum `6` times the indicator function of `(-5.1, -1.3) x (-1.9, 2.1)` |

The third example has an initial datum in L2 but not in H^(1/2) (Theorem 4.9 of the manuscript).
Its L2 projection is computed exactly (the datum is a product of functions of x and of y).

The studies are

| study         | what                                                                              |
|---------------|-----------------------------------------------------------------------------------|
| `convergence` | L2 errors at the final time (and their maxima in time), degrees 1, 2, 3, meshes `n x n` with `n` up to 128 (up to 256 for degree 1) |
| `propagation` | snapshots of `u_h` and `u_h` along `y = 0` (both examples, degree 3)              |
| `timestep`    | temporal error: degree 3, one mesh per example, time steps `dt` and `dt / 4`       |
| `rough`       | Example 3, degrees 0, 1, 2: maximum over time of the differences `\|u_h - u_{h/2}\|` of consecutive meshes (`n` up to 256), and the time integral of the squared L2 norm of the HDG gradient `(q_h, s_h)` (discrete smoothing estimate, Proposition 4.6), with homogeneous and with periodic boundary conditions (`n` up to 128) |

## Running the experiments

Requirements: a C++20 compiler, CMake 3.18 or newer, LAPACK, Python 3.9 or newer with NumPy,
SciPy and Matplotlib, and the git submodules of HyperHDG (nanobind, tensor product polynomials).
Then,

```sh
git clone --recursive https://github.com/HyperHDG/HyperHDG.git
cd HyperHDG
python3 -m pip install numpy scipy matplotlib cmake      # if not available otherwise
python3 reproducibles_python/zakharov_kuznetsov/selftest.py          # a few seconds
python3 reproducibles_python/zakharov_kuznetsov/run_experiments.py --jobs 4
```

The C++ modules (one per degree and example) are compiled on the first run into
`.hyperhdg-cache/`, which takes about a minute, with at most four compiler processes (set
`CMAKE_BUILD_PARALLEL_LEVEL` to change this). Every run is single threaded; `--jobs` sets the
number of runs at the same time (and should not exceed the number of fast cores). The complete
studies (58 runs, about eleven hours of CPU time on a recent Apple M-series machine) take about
three hours with four jobs and need about 10 GB of memory. Six jobs save half an hour, since the
longest run (Example 2, `k = 3`, `n = 128`, about two hours) dominates, but need up to 14 GB (the
largest run, Example 3 with `k = 2` and `n = 256`, needs 5 GB).
`--only convergence propagation timestep rough`, `--examples cnoidal solitons`, `--degrees 1 2 3`
and `--meshes ...` (replaces the default meshes, e.g. `--degrees 1 --meshes 256`; the last three
options do not apply to the study `rough`) select parts, and
`--quick` runs the coarse meshes only (a few minutes). The results are written to
`output/zakharov_kuznetsov/results/` (ignored by git), or to the directory given by `--output`:

- `convergence_<example>_p<k>_n<n>.json`: errors (at the final time, at `t = 1` for Example 2,
  maximum over time, and their history), norms, mass, numbers of unknowns, time steps, and Newton
  statistics of every run; `timestep_<example>.json`: the temporal error; `timing_*.json`: the run
  times of these runs,
- `rough_p<k>_n<n>.json`, `rough_periodic_p<k>_n<n>.json`: Example 3, the L2 norm of `u_h`
  every 0.05, the time integral of the squared norm of the HDG gradient (Runge--Kutta quadrature:
  weights `b_i` at the stages) and its maximum over the stages, and Newton statistics;
  `rough_difference_p<k>_n<n>.json`: `\|u_h(t) - u_{h/2}(t)\|` every 0.05 (computed exactly on the
  finer mesh) and its maximum over time; `rough_error_p<k>_n<n>.json`: the error against the
  finest run of the highest degree every 0.05 (at `t = 0` the exact projection error),
- `propagation_<example>.npz`: the snapshots on a grid and `u_h` along `y = 0`;
  `rough_p<k>_n<n>.npz`: the coefficients of `u_h` every 0.05 (input of the differences),
- `table_convergence_<example>.tex` (and `table_convergence_solitons_t1.tex` for the collision
  time `t = 1`): the bodies of the convergence tables (error and rate for every degree);
  `table_rough_errors_t0.tex`, `table_rough_errors_T.tex`, `table_rough_smoothing.tex`: the
  tables of Example 3,
- `convergence.pdf`, `propagation_<example>.pdf`, `solitons_profiles.pdf`, `solitons_xt.pdf`,
  `rough_snapshots.pdf`: the figures of the manuscript (`plots.py` redraws them from the result
  files),
- `environment.json`: versions of Python, NumPy, SciPy, the platform and the total run time.

Other machines reproduce the results of the manuscript up to rounding errors (the Newton
iterations stop at relative step sizes of `1e-10`). With `--reference DIR`, the errors are compared
at the end of a run with the result files in `DIR` (e.g. those of an earlier run), and the largest
relative deviation is printed. Since the result files contain no run times, two result directories
can also be compared directly, e.g. by `diff -r DIR output/zakharov_kuznetsov/results`.

## Method

- **Space.** `include/HyperHDG/local_solver/zakharov_kuznetsov.hxx`: on each rectangle, the
  auxiliary unknowns `p, q, r, s` are eliminated (the tensor product Legendre basis has a diagonal
  mass matrix), so the local nonlinear problem has `(k+1)^2` unknowns. It is solved by Newton's
  method. The condensed residual (transmission conditions) and its Jacobian with respect to the
  traces follow from the local solution (implicit function theorem). The convective flux is
  `(u^2 + u^ u + u^2) / 6`, i.e. `tau_f` equals its smallest energy-stable value. The stabilization
  parameters are `tau_pu^+ = tau_pu^- = tau_ru = -10` and `tau_qu^+ = tau_su^+ = tau_pq^- = 0`,
  so `alpha_L = alpha_R = alpha_H = 10` (Assumption 3.1 of the manuscript).
- **Global loop.** `include/HyperHDG/global_loop/nonlinear.hxx` (`GlobalLoop::Nonlinear`)
  evaluates the condensed residual and the triplets of its Jacobian in one sweep over the elements
  (parallel with OpenMP if enabled), and reads and writes the per-element state (local solution
  and old value) for the time stepping, which is driven from Python. Its `norms` return the
  squared L2 norm and the integral of `u_h` and the squared L2 norms of the HDG gradient
  `(q_h, s_h)`, which the local solver recovers from `u_h` and the traces.
- **Time.** Diagonally implicit Runge--Kutta methods with equal diagonal entries; every stage is
  one implicit HDG problem. The experiments use the three-stage method of order four of Crouzeix
  (`sdirk4` in `common.py`), with `dt = theta h / c` (`c` is the speed of the fastest wave in x),
  `theta = 0.1` in Example 1 and `theta = 0.05` in Example 2, whose time-dependent boundary data
  reduce the temporal order to about three. The study `timestep` compares with `dt / 4`.
  The method is A-stable and algebraically stable, so the discrete L2 norm does not increase for
  periodic or homogeneous boundary data, as in Lemma 3.2 of the manuscript. The implicit midpoint
  rule (`midpoint`) and a third-order method (`sdirk3`) are available as well.
- **Nonlinear and linear solvers.** Newton's method for the traces of every stage, with a
  polynomial predictor from the last stages and Jacobians that are reused as long as the iteration
  contracts fast. The sparse LU factorization (SuperLU) uses a geometric nested dissection order of
  the faces and diagonal pivots.
- **Meshes.** Uniform `n x n` meshes written as `.geo` files (periodic meshes identify the faces
  of opposite boundaries).

## Files

- `parameters.hxx`: the exact solutions of both examples (with a self-contained evaluation of the
  Jacobi elliptic function `cn`).
- `common.py`: compilation of the modules, meshes, nested dissection, time stepping, Newton's
  method.
- `run_experiments.py`: the studies; `plots.py`: tables and figures; `selftest.py`: quick checks
  (conservation of mass, decay of the L2 norm, convergence rates on coarse meshes).
