#!/usr/bin/env python3
"""Quick checks of the HDG method for the Zakharov--Kuznetsov equation (a few seconds).

    python3 reproducibles_python/zakharov_kuznetsov/selftest.py

1. Periodic data (Example 1): the integral of u_h is conserved, and the L2 norm does not increase
   in any time step (energy stability, Lemma 3.2 of the manuscript, carried over to the time
   discretization since the Runge--Kutta methods are algebraically stable).
2. Both examples: the L2 error decreases at least with order k + 1/2 - 0.3 from n to 2n.
3. Example 2: the HDG gradient (q_h, s_h) approximates the gradient of the exact solution.
4. Example 3 (L2 datum, homogeneous boundary conditions): the projection of the datum keeps its
   integral, and the L2 norm does not increase in any time step.
"""

import math
import os
import sys

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402

import common  # noqa: E402


def check_energy_and_mass(degree=2, n=8, scheme="sdirk4"):
    sim = common.Simulation(degree, n, "cnoidal", dt=0.005, scheme=scheme)
    norm, mass = sim.norms()
    for _ in range(20):
        sim.step()
        new_norm, new_mass = sim.norms()
        assert new_norm <= norm * (1.0 + 1e-13), f"L2 norm increased: {norm} -> {new_norm}"
        assert abs(new_mass - mass) <= 1e-11 * abs(mass), f"mass changed: {mass} -> {new_mass}"
        norm = new_norm
    print(f"  energy and mass ({scheme}, k = {degree}, n = {n}): ok")


def check_rate(example, degree, n, final_time, dt):
    errors = []
    for m in (n, 2 * n):
        sim = common.Simulation(degree, m, example, dt=dt, scheme="sdirk4")
        sim.run(final_time)
        errors.append(sim.error())
    rate = math.log2(errors[0] / errors[1])
    assert rate >= degree + 0.5 - 0.3, f"{example}, k = {degree}: rate {rate:.2f} too small"
    print(f"  {example}, k = {degree}: errors {errors[0]:.3e}, {errors[1]:.3e}, "
          f"rate {rate:.2f}: ok")


def exact_gradient_sq_solitons(t, n_points=400):
    """Integral of |grad u|^2 = 8 V_X^2 for Example 2 (Gauss quadrature)."""
    points, weights = np.polynomial.legendre.leggauss(n_points)
    x, w = 10.0 * points, 10.0 * weights
    big_x = x[:, None] + x[None, :]
    s = 2.0 * (t - 1.0)
    a = 3.0 + 4.0 * np.cosh(big_x - s) + np.cosh(2.0 * big_x - 8.0 * s)
    b = 3.0 * np.cosh(0.5 * (big_x - 7.0 * s)) + np.cosh(0.5 * (3.0 * big_x - 9.0 * s))
    a_x = 4.0 * np.sinh(big_x - s) + 2.0 * np.sinh(2.0 * big_x - 8.0 * s)
    b_x = 1.5 * (np.sinh(0.5 * (big_x - 7.0 * s)) + np.sinh(0.5 * (3.0 * big_x - 9.0 * s)))
    v_x = 18.0 * (a_x * b - 2.0 * a * b_x) / b ** 3
    return float(np.einsum("i,j,ij->", w, w, 8.0 * v_x ** 2))


def check_gradient(degree=3, n=32, dt=1e-3):
    sim = common.Simulation(degree, n, "solitons", dt=dt, scheme="sdirk4")
    sim.track_gradient = True
    sim.step()
    exact = exact_gradient_sq_solitons(0.5 * dt)
    deviation = abs(sim.gradient_integral / dt - exact) / exact
    assert deviation < 1e-3, f"HDG gradient: relative deviation {deviation:.2e}"
    print(f"  HDG gradient (solitons, k = {degree}, n = {n}): relative deviation of the squared "
          f"norm {deviation:.1e}: ok")


def check_rough(degree=1, n=16):
    sim = common.Simulation(degree, n, "rough", dt=0.0125, scheme="sdirk4")
    datum = common.ROUGH_DATUM
    x0, x1, y0, y1 = datum["rectangle"]
    norm, mass = sim.norms()
    exact_mass = datum["height"] * (x1 - x0) * (y1 - y0)
    assert abs(mass - exact_mass) <= 1e-12 * exact_mass, f"projection: mass {mass}"
    assert norm <= datum["height"] * math.sqrt((x1 - x0) * (y1 - y0)), "projection: L2 norm"
    for _ in range(10):
        sim.step()
        new_norm = sim.norms()[0]
        assert new_norm <= norm * (1.0 + 1e-13), f"L2 norm increased: {norm} -> {new_norm}"
        norm = new_norm
    print(f"  L2 datum (k = {degree}, n = {n}): projection and energy: ok")


def main():
    check_energy_and_mass(scheme="sdirk4")
    check_energy_and_mass(scheme="midpoint")
    check_rate("cnoidal", 2, 16, 0.05, 0.0025)
    check_rate("solitons", 2, 16, 0.05, 0.0025)
    check_gradient()
    check_rough()
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
