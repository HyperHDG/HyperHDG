#!/usr/bin/env python3
"""Numerical experiments for the HDG method for the Zakharov--Kuznetsov equation.

    python3 reproducibles_python/zakharov_kuznetsov/run_experiments.py [--jobs 4] [--quick]

Studies (select with --only):
  convergence   L2 errors at the final time for Examples 1 and 2, degrees 1 to 3, uniform meshes
                (degree 1 on one finer mesh, see EXTRA_MESHES)
  propagation   snapshots of u_h for the figures (both examples, degree 3; part of the
                convergence run of this degree and mesh)
  timestep      temporal error: degree 3, one mesh per example, time steps dt and dt / 4
  rough         Example 3, L2 datum (indicator function of a rectangle), degrees 0 to 2:
                errors against the finest run of the highest degree, differences of the solutions
                on consecutive meshes, and the time integral of the squared HDG gradient, with
                homogeneous and with periodic boundary conditions
                (--examples, --degrees and --meshes do not apply)

Every run is a single-threaded process; --jobs runs several at the same time. The results go to
output/zakharov_kuznetsov/results/ (or --output): one JSON file per convergence run, the
snapshots as .npz, the tables (.tex) and the figures (.pdf, written by plots.py). With
--reference DIR, the errors are compared at the end with the result files in DIR.
"""

import argparse
import json
import math
import os
import platform
import re
import sys
import time

# One thread per run (set before NumPy is imported); parallelism comes from --jobs.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import multiprocessing  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402

import common  # noqa: E402

# --------------------------------------------------------------------------------------------------
# Setup of the studies.
# --------------------------------------------------------------------------------------------------

DEGREES = (1, 2, 3)
MESHES = {"cnoidal": (8, 16, 32, 64, 128), "solitons": (16, 32, 64, 128)}
# k = 1 is preasymptotic up to n = 128 and is computed on one more mesh.
EXTRA_MESHES = {("cnoidal", 1): (256,), ("solitons", 1): (256,)}
SCHEME = "sdirk4"
# Time steps: dt = CFL * h / speed with the speed of the fastest wave in x (Example 1: c = 4.71,
# Example 2: 8). The temporal error is then far below the spatial error (the time-dependent
# boundary data of Example 2 reduce the temporal order to about three, hence the smaller CFL).
CFL = {"cnoidal": 0.1, "solitons": 0.05, "rough": 0.1, "rough_periodic": 0.1}
# Example 3: the solitary wave that forms from the datum moves with speed below 4.
SPEED = {"cnoidal": 4.712, "solitons": 8.0, "rough": 4.0, "rough_periodic": 4.0}
SNAPSHOT_TIMES = {"cnoidal": (0.0, 0.5, 1.0), "solitons": (0.0, 0.5, 1.0, 1.5, 2.0)}
PROPAGATION = {"cnoidal": (3, 64), "solitons": (3, 128)}  # (degree, n)
QUICK_MESHES = {"cnoidal": (8, 16), "solitons": (16, 32)}
TIMESTEP = {"cnoidal": (3, 32), "solitons": (3, 64)}  # (degree, n)
# Example 3 (L2 datum): degrees and meshes, homogeneous and periodic boundary conditions; u_h is
# stored every ROUGH_EVERY for the differences of consecutive meshes.
ROUGH_DEGREES = (0, 1, 2)
ROUGH_MESHES = {"rough": (16, 32, 64, 128, 256), "rough_periodic": (16, 32, 64, 128)}
QUICK_ROUGH_MESHES = {"rough": (16, 32), "rough_periodic": (16, 32)}
ROUGH_EVERY = 0.05


def time_step(example, n):
    """Time step for an n x n mesh; the final time is a multiple of it."""
    box = common.EXAMPLES[example]["box"]
    h = (box[1] - box[0]) / n
    final_time = common.EXAMPLES[example]["T"]
    n_steps = int(np.ceil(final_time * SPEED[example] / (CFL[example] * h)))
    n_steps = 40 * int(np.ceil(n_steps / 40))  # output times (multiples of 0.05) are steps
    return final_time / n_steps


# --------------------------------------------------------------------------------------------------
# Runs.
# --------------------------------------------------------------------------------------------------

TIMING_KEYS = ("runtime", "time_factorize", "time_linearize", "time_residual", "time_solve")


def write_result(out_dir, name, result):
    """<name>.json without run times (comparable between machines), timing_<name>.json."""
    timing = {k: v for k, v in result.items() if k in TIMING_KEYS}
    newton = result.get("newton", {})
    timing.update({k: v for k, v in newton.items() if k in TIMING_KEYS})
    result = {k: v for k, v in result.items() if k not in TIMING_KEYS}
    if newton:
        result["newton"] = {k: v for k, v in newton.items() if k not in TIMING_KEYS}
    with open(os.path.join(out_dir, f"{name}.json"), "w") as file:
        json.dump(result, file, indent=1)
    if timing:
        with open(os.path.join(out_dir, f"timing_{name}.json"), "w") as file:
            json.dump(timing, file, indent=1)


def convergence_run(task):
    """One example, degree, and mesh: errors at the final time (and their maximum in time).

    task = (example, degree, n, out_dir[, n_sub]); with n_sub, the snapshots of u_h are stored as
    well (see Snapshots).
    """
    example, degree, n, out_dir = task[:4]
    start = time.perf_counter()
    info = common.EXAMPLES[example]
    dt = time_step(example, n)
    sim = common.Simulation(degree, n, example, dt, scheme=SCHEME)
    snapshots = Snapshots(example, n, task[4], dt) if len(task) > 4 else None
    norm0, mass0 = sim.norms()
    record = {"error_max": sim.error(), "times": [0.0], "errors": [sim.error()]}

    def callback(s):
        err = s.error()
        record["error_max"] = max(record["error_max"], err)
        record["times"].append(s.t)
        record["errors"].append(err)
        if snapshots is not None:
            snapshots.store(s)

    if snapshots is not None:
        snapshots.store(sim)
    sim.run(info["T"], callback=callback)
    if snapshots is not None:
        snapshots.save(os.path.join(out_dir, f"propagation_{example}.npz"), degree)
    norm, mass = sim.norms()
    box = info["box"]
    result = {
        "example": example, "degree": degree, "n": n, "h": (box[1] - box[0]) / n,
        "dt": dt, "steps": sim.stats["steps"], "scheme": SCHEME, "T": info["T"],
        "unknowns": sim.size, "error": sim.error(), "error_max": record["error_max"],
        "times": record["times"][:: max(1, len(record["times"]) // 200)],
        "errors": record["errors"][:: max(1, len(record["errors"]) // 200)],
        "norm_initial": norm0, "norm_final": norm, "mass_initial": mass0, "mass_final": mass,
        "taus": sim.taus, "newton": {k: v for k, v in sim.stats.items()},
        "runtime": time.perf_counter() - start,
    }
    # error at the collision time of Example 2 (t = 1)
    if example == "solitons":
        index = int(np.argmin(np.abs(np.asarray(record["times"]) - 1.0)))
        result["error_t1"] = record["errors"][index]
        result["t1"] = record["times"][index]
    write_result(out_dir, f"convergence_{example}_p{degree}_n{n}", result)
    print(f"  {example:8s} p={degree} n={n:4d}: error {result['error']:.3e} "
          f"({result['runtime']:.0f} s)", flush=True)
    return result


class Snapshots:
    """u_h on a grid at the snapshot times, and on the line y = 0 at 20 times per unit time."""

    def __init__(self, example, n, n_sub, dt):
        self.n, self.n_sub, self.dt = n, n_sub, dt
        self.targets = list(SNAPSHOT_TIMES[example])
        self.data, self.profile_times, self.profiles = {}, [], []

    def store(self, s):
        if self.targets and abs(s.t - self.targets[0]) < 0.5 * self.dt:
            x, y, u = s.values_on_grid(self.n_sub)
            self.data[f"u_{self.targets[0]:.2f}"] = u
            self.data[f"error_{self.targets[0]:.2f}"] = np.array(s.error())
            self.targets.pop(0)
            self.data.setdefault("x", x)
            self.data.setdefault("y", y)
        # y = 0 is the lower edge of the elements of the row j = n / 2 (n is even)
        if abs(s.t * 20 - round(s.t * 20)) < 0.5 * self.dt * 20:
            x, y, u = s.values_on_grid(abscissas=np.arange(self.n_sub) / self.n_sub)
            row = (self.n // 2) * self.n_sub
            assert abs(y[row, 0]) < 1e-12
            self.data.setdefault("profile_x", x[row])
            self.profile_times.append(s.t)
            self.profiles.append(u[row])

    def save(self, path, degree):
        np.savez_compressed(path, profile_times=np.array(self.profile_times),
                            profiles=np.array(self.profiles), dt=self.dt, degree=degree,
                            n=self.n, **self.data)


def rough_run(task):
    """Example 3 (L2 datum) on one mesh: u_h every ROUGH_EVERY (coefficients, .npz), its L2
    norm, and the integral over time of the squared L2 norm of the HDG gradient (q_h, s_h), the
    left-hand side of the discrete smoothing estimate (Proposition 4.6 of the manuscript)."""
    example, degree, n, out_dir = task
    start = time.perf_counter()
    info = common.EXAMPLES[example]
    dt = time_step(example, n)
    sim = common.Simulation(degree, n, example, dt, scheme=SCHEME)
    sim.track_gradient = True
    every = int(round(ROUGH_EVERY / dt))
    assert abs(every * dt - ROUGH_EVERY) < 1e-12, "output times must be time steps"
    norm0, mass0 = sim.norms()
    record = {"times": [0.0], "norms": [norm0], "gradient_integrals": [0.0]}
    coefficients = [sim.u()]

    def callback(s):
        if s.stats["steps"] % every == 0:
            record["times"].append(s.t)
            record["norms"].append(s.norms()[0])
            record["gradient_integrals"].append(s.gradient_integral)
            coefficients.append(s.u())

    sim.run(info["T"], callback=callback)
    norm, mass = sim.norms()
    # error at t = 0: ||u_0 - P u_0||^2 = ||u_0||^2 - ||P u_0||^2 (exact projection)
    x0, x1, y0, y1 = info["datum"]["rectangle"]
    datum_norm_sq = info["datum"]["height"] ** 2 * (x1 - x0) * (y1 - y0)
    projection_error = math.sqrt(max(datum_norm_sq - norm0 ** 2, 0.0))
    name = f"{example}_p{degree}_n{n}"
    np.savez_compressed(os.path.join(out_dir, f"{name}.npz"), times=np.array(record["times"]),
                        coefficients=np.array(coefficients))
    box = info["box"]
    result = {
        "example": example, "degree": degree, "n": n, "h": (box[1] - box[0]) / n, "dt": dt,
        "steps": sim.stats["steps"], "scheme": SCHEME, "T": info["T"], "unknowns": sim.size,
        "norm_initial": norm0, "norm_final": norm, "mass_initial": mass0, "mass_final": mass,
        "projection_error": projection_error, "gradient_integral": sim.gradient_integral,
        "gradient_max": sim.gradient_max, **record,
        "taus": sim.taus, "newton": dict(sim.stats), "runtime": time.perf_counter() - start,
    }
    write_result(out_dir, name, result)
    print(f"  {example:14s} p={degree} n={n:4d}: |u_h(T)| = {norm:.4f}, int |G_h|^2 = "
          f"{sim.gradient_integral:.4g} ({result['runtime']:.0f} s)", flush=True)
    return result


def rough_differences(out_dir, example="rough"):
    """Differences ||u_h(t) - u_{h/2}(t)|| of consecutive meshes at the output times (from the
    .npz files of rough_run), one result file per pair: their maximum over the output times
    ("difference"), and their values at t = 0 and t = T."""
    runs = {}
    for name in os.listdir(out_dir):
        match = re.fullmatch(rf"{example}_p(\d+)_n(\d+)\.npz", name)
        if match:
            runs[(int(match[1]), int(match[2]))] = os.path.join(out_dir, name)
    box = common.EXAMPLES[example]["box"]
    for (degree, n), path in sorted(runs.items()):
        if (degree, 2 * n) not in runs:
            continue
        coarse, fine = np.load(path), np.load(runs[(degree, 2 * n)])
        times = coarse["times"]
        assert np.allclose(times, fine["times"]), "different output times"
        differences = [common.l2_difference(coarse["coefficients"][i], fine["coefficients"][i],
                                            n, 2 * n, degree, box) for i in range(times.size)]
        write_result(out_dir, f"{example}_difference_p{degree}_n{n}", {
            "example": example, "degree": degree, "n": n, "n_fine": 2 * n,
            "times": times.tolist(), "differences": differences,
            "difference": max(differences), "difference_initial": differences[0],
            "difference_final": differences[-1]})


def rough_errors(out_dir, example="rough"):
    """Errors of Example 3, whose exact solution is unknown, one result file per run: at t = 0
    the exact projection error (from rough_run), at the later output times the difference to the
    reference solution, the run of the highest degree on the finest mesh (which has no error
    file)."""
    runs = {}
    for name in os.listdir(out_dir):
        match = re.fullmatch(rf"{example}_p(\d+)_n(\d+)\.npz", name)
        if match:
            runs[(int(match[1]), int(match[2]))] = name[:-4]
    if not runs:
        return
    ref_degree, ref_n = max(runs, key=lambda key: (key[1], key[0]))
    reference = np.load(os.path.join(out_dir, f"{runs[(ref_degree, ref_n)]}.npz"))
    box = common.EXAMPLES[example]["box"]
    for (degree, n), name in sorted(runs.items()):
        if (degree, n) == (ref_degree, ref_n) or ref_n % n:
            continue
        run = np.load(os.path.join(out_dir, f"{name}.npz"))
        with open(os.path.join(out_dir, f"{name}.json")) as file:
            projection_error = json.load(file)["projection_error"]
        times = run["times"]
        assert np.allclose(times, reference["times"]), "different output times"
        errors = [projection_error]
        errors += [common.l2_difference(run["coefficients"][i], reference["coefficients"][i], n,
                                        ref_n, degree, box, ref_degree)
                   for i in range(1, times.size)]
        write_result(out_dir, f"{example}_error_p{degree}_n{n}", {
            "example": example, "degree": degree, "n": n, "h": (box[1] - box[0]) / n,
            "reference": runs[(ref_degree, ref_n)], "times": times.tolist(), "errors": errors,
            "error_initial": errors[0], "error_final": errors[-1], "error_max": max(errors),
            "time_of_error_max": float(times[int(np.argmax(errors))])})


def timestep_run(task):
    """Difference of the solutions for dt and dt / 4 at the final time (temporal error)."""
    example, degree, n, out_dir = task
    start = time.perf_counter()
    info = common.EXAMPLES[example]
    dt = time_step(example, n)
    runs = []
    for factor in (1, 4):
        sim = common.Simulation(degree, n, example, dt / factor, scheme=SCHEME)
        sim.run(info["T"])
        runs.append(sim)
    box = info["box"]
    area = (box[1] - box[0]) * (box[3] - box[2]) / n ** 2
    difference = float(np.sqrt(area * np.sum((runs[0].u() - runs[1].u()) ** 2)))
    result = {"example": example, "degree": degree, "n": n, "dt": dt, "T": info["T"],
              "error_dt": runs[0].error(), "error_dt4": runs[1].error(),
              "difference": difference, "runtime": time.perf_counter() - start}
    write_result(out_dir, f"timestep_{example}", result)
    print(f"  timestep {example} p={degree} n={n}: |u(dt) - u(dt/4)| = {difference:.3e}, "
          f"error {result['error_dt']:.3e}", flush=True)


def compare_with_reference(out_dir, reference):
    """Largest relative deviation of the errors from the result files in reference."""
    if not os.path.isdir(reference):
        print(f"no comparison: {reference} is not a directory", flush=True)
        return
    if os.path.abspath(out_dir) == os.path.abspath(reference):
        return
    keys = ("error", "error_t1", "error_max", "error_initial", "error_final", "difference",
            "difference_final", "gradient_integral", "norm_final")
    worst = 0.0
    compared = 0
    for name in sorted(os.listdir(out_dir)):
        ref_path = os.path.join(reference, name)
        if name.startswith("timing_") or not name.endswith(".json") or \
                not os.path.isfile(ref_path) or name == "environment.json":
            continue
        with open(os.path.join(out_dir, name)) as file, open(ref_path) as ref_file:
            new, ref = json.load(file), json.load(ref_file)
        if new.get("reference") != ref.get("reference"):  # errors against another solution
            continue
        for key in keys:
            if key in new and key in ref and ref[key] != 0.0:
                worst = max(worst, abs(new[key] - ref[key]) / abs(ref[key]))
        compared += 1
    if compared:
        print(f"compared {compared} result files with {reference}: largest relative deviation "
              f"of the errors {worst:.1e}", flush=True)


def run_task(task):
    kind, payload = task
    run = {"convergence": convergence_run, "propagation": convergence_run,
           "timestep": timestep_run, "rough": rough_run}[kind]
    return run(payload)


# --------------------------------------------------------------------------------------------------
# Main.
# --------------------------------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    studies = ["convergence", "propagation", "timestep", "rough"]
    parser.add_argument("--only", nargs="+", default=studies, choices=studies)
    parser.add_argument("--examples", nargs="+", default=["cnoidal", "solitons"],
                        choices=["cnoidal", "solitons"],
                        help="examples of the studies convergence, propagation and timestep")
    parser.add_argument("--degrees", nargs="+", type=int, default=list(DEGREES),
                        help="polynomial degrees of the convergence study")
    parser.add_argument("--meshes", nargs="+", type=int, default=None,
                        help="meshes n of the convergence study instead of the default ones "
                             "(e.g. --degrees 1 --meshes 256)")
    parser.add_argument("--jobs", type=int, default=1, help="number of runs at the same time")
    parser.add_argument("--quick", action="store_true", help="coarse meshes only")
    parser.add_argument("--output", default=os.path.join(common.REPO, "output",
                                                         "zakharov_kuznetsov", "results"))
    parser.add_argument("--reference", default=None, metavar="DIR",
                        help="directory with result files of an earlier run: compare the errors "
                             "with them at the end")
    opt = parser.parse_args()
    os.makedirs(opt.output, exist_ok=True)

    # Compile all modules first (serially), so that the parallel runs only import them.
    modules = []
    if {"convergence", "propagation", "timestep"} & set(opt.only):
        modules += [(example, degree) for example in opt.examples for degree in DEGREES]
    if "rough" in opt.only:
        modules += [(example, degree) for example in ROUGH_MESHES for degree in ROUGH_DEGREES]
    for example, degree in modules:
        common.solver_class(degree, example)

    def meshes(example, degree):
        if opt.meshes is not None:
            return tuple(opt.meshes)
        if opt.quick:
            return QUICK_MESHES[example]
        return MESHES[example] + EXTRA_MESHES.get((example, degree), ())

    tasks = []
    # The propagation run of an example is the convergence run of its degree and mesh with
    # snapshots.
    snapshot_runs = {}
    if "propagation" in opt.only:
        for example in opt.examples:
            degree, n = (2, QUICK_MESHES[example][-1]) if opt.quick else PROPAGATION[example]
            snapshot_runs[(example, degree, n)] = ("propagation",
                                                   (example, degree, n, opt.output, 4))
    if "timestep" in opt.only and not opt.quick:
        tasks += [("timestep", (example, *TIMESTEP[example], opt.output))
                  for example in opt.examples if TIMESTEP[example][0] in opt.degrees]
    if "convergence" in opt.only:
        tasks += [snapshot_runs.pop((example, degree, n),
                                    ("convergence", (example, degree, n, opt.output)))
                  for example in opt.examples for degree in opt.degrees
                  for n in meshes(example, degree)]
    tasks += [task for task in snapshot_runs.values() if task[1][1] in opt.degrees]
    if "rough" in opt.only:
        rough_meshes = QUICK_ROUGH_MESHES if opt.quick else ROUGH_MESHES
        tasks += [("rough", (example, degree, n, opt.output))
                  for example in rough_meshes for degree in ROUGH_DEGREES
                  for n in rough_meshes[example]]
    # expensive runs first; cost ~ elements x (k + 1)^3 x time steps (dt and dt / 4 in timestep)
    def cost(task):
        kind, (example, degree, n) = task[0], task[1][:3]
        steps = common.EXAMPLES[example]["T"] / time_step(example, n)
        return n ** 2 * (degree + 1) ** 3 * steps * (5 if kind == "timestep" else 1)

    tasks.sort(key=cost, reverse=True)

    start = time.perf_counter()
    print(f"{len(tasks)} runs, {opt.jobs} at a time", flush=True)
    if opt.jobs > 1:
        with multiprocessing.get_context("spawn").Pool(opt.jobs, maxtasksperchild=1) as pool:
            list(pool.imap_unordered(run_task, tasks))
    else:
        for task in tasks:
            run_task(task)

    with open(os.path.join(opt.output, "environment.json"), "w") as file:
        json.dump({"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__,
                   "platform": platform.platform(), "machine": platform.machine(),
                   "jobs": opt.jobs, "runtime": time.perf_counter() - start}, file, indent=1)

    if "rough" in opt.only:
        rough_differences(opt.output)
        rough_errors(opt.output)
    import plots
    plots.main(["--results", opt.output])
    if opt.reference:
        compare_with_reference(opt.output, opt.reference)


if __name__ == "__main__":
    main()
