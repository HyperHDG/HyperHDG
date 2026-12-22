"""HDG method for the Zakharov--Kuznetsov equation: module, meshes, and time stepping.

The spatial discretization is LocalSolver::ZakharovKuznetsov with GlobalLoop::Nonlinear (C++,
compiled on first use by python/hyperhdg.py). Every implicit stage (u - z) / delta + A(u) = 0
is a nonlinear system for the numerical traces, solved by Newton's method with sparse LU
factorizations (scipy). The time integrators are diagonally implicit Runge--Kutta methods with
equal diagonal entries; the implicit midpoint rule is the one-stage case.
"""

import hashlib
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "python"))
import hyperhdg  # noqa: E402  (python/hyperhdg.py)

# At most four compiler processes when a module is built (hyperhdg passes this on to cmake).
os.environ.setdefault("CMAKE_BUILD_PARALLEL_LEVEL", "4")

# --------------------------------------------------------------------------------------------------
# Examples of the manuscript.
# --------------------------------------------------------------------------------------------------

EXAMPLES = {
    # Example 1: periodic traveling wave on (-pi, pi)^2, periodic boundary conditions.
    "cnoidal": {"params": "ZK::CnoidalWave", "box": (-math.pi, math.pi, -math.pi, math.pi),
                "periodic": True, "T": 1.0},
    # Example 2: two oblique line solitons on (-10, 10)^2, boundary data of the exact solution.
    "solitons": {"params": "ZK::TwoSolitons", "box": (-10.0, 10.0, -10.0, 10.0),
                 "periodic": False, "T": 2.0},
}
# Example 3 (L2 initial datum, Theorem 4.9 of the manuscript): u_0 = height * indicator function
# of a rectangle whose edges lie on no mesh line, with homogeneous boundary conditions (u = 0 on
# the boundary, u_x = 0 on the right boundary). The exact solution is unknown. "rough_periodic"
# is the same datum with periodic boundary conditions, for which the discrete smoothing estimate
# fails (remark at the end of Section 4 of the manuscript).
ROUGH_DATUM = {"height": 6.0, "rectangle": (-5.1, -1.3, -1.9, 2.1)}
for _name, _periodic in (("rough", False), ("rough_periodic", True)):
    EXAMPLES[_name] = {"params": "LocalSolver::ZakharovKuznetsovParametersDefault",
                       "box": (-10.0, 10.0, -10.0, 10.0), "periodic": _periodic, "T": 1.0,
                       "datum": ROUGH_DATUM, "module": "rough"}  # same C++ type: one module

# Stabilization parameters. Assumption 3.1 of the manuscript: alpha_L, alpha_R, alpha_H >= 0
# (here all three are 10), tau_f = tau_tilde + tau_f0 with tau_f0 >= 0.
TAUS = {"tau_pu_p": -10.0, "tau_pu_m": -10.0, "tau_pq_m": 0.0, "tau_qu_p": 0.0, "tau_su_p": 0.0,
        "tau_ru": -10.0, "tau_f0": 0.0}


def alphas(taus):
    """alpha_L, alpha_R, alpha_H of (3.10) in the manuscript."""
    return (-taus["tau_pu_p"] - 0.5 * (taus["tau_qu_p"] ** 2 + taus["tau_su_p"] ** 2),
            -taus["tau_pu_m"] - 0.5 * taus["tau_pq_m"] ** 2,
            -taus["tau_ru"])


# Diagonally implicit Runge--Kutta methods (A, b, c) with equal diagonal entries.
def _crouzeix4():
    g = 0.5 + math.cos(math.pi / 18.0) / math.sqrt(3.0)
    d = 1.0 / (6.0 * (2.0 * g - 1.0) ** 2)
    return ([[g, 0.0, 0.0], [0.5 - g, g, 0.0], [2.0 * g, 1.0 - 4.0 * g, g]],
            [d, 1.0 - 2.0 * d, d], [g, 0.5, 1.0 - g])


def _sdirk3():
    g = (3.0 + math.sqrt(3.0)) / 6.0
    return [[g, 0.0], [1.0 - 2.0 * g, g]], [0.5, 0.5], [g, 1.0 - g]


SCHEMES = {
    "midpoint": ([[0.5]], [1.0], [0.5]),  # implicit midpoint rule, order 2
    "sdirk3": _sdirk3(),                   # Norsett / Crouzeix, order 3, algebraically stable
    "sdirk4": _crouzeix4(),                # Crouzeix, three stages, order 4, A-stable
}
SCHEME_ORDER = {"midpoint": 2, "sdirk3": 3, "sdirk4": 4}

# --------------------------------------------------------------------------------------------------
# C++ module.
# --------------------------------------------------------------------------------------------------

MODULE = """\
#include <HyperHDG/bind_python.hxx>

#include <HyperHDG/geometry/file.hxx>
#include <HyperHDG/node_descriptor/file.hxx>
#include <HyperHDG/topology/file.hxx>

#include <HyperHDG/global_loop/nonlinear.hxx>
#include <HyperHDG/local_solver/zakharov_kuznetsov.hxx>

#include "reproducibles_python/zakharov_kuznetsov/parameters.hxx"

using HDG = GlobalLoop::Nonlinear<
  Topology::File<2, 2>,
  Geometry::File<2, 2>,
  NodeDescriptor::File<2, 2>,
  LocalSolver::ZakharovKuznetsov<{degree}, {params}, double> >;

NB_MODULE({module}, m)
{{
  HyperHDG::bind_python<HDG, std::string, std::vector<double> >(m, "{name}");
}}
"""


def solver_class(degree, example):
    """Compile (once) and return the solver class of a polynomial degree and an example."""
    params = EXAMPLES[example]["params"]
    name = f"ZK_{EXAMPLES[example].get('module', example)}_P{degree}"
    code = MODULE.format(degree=degree, params=params, module=name.lower(), name=name)
    module = hyperhdg.load(code, cache_dir=os.path.join(REPO, ".hyperhdg-cache"))
    return module[name]


# --------------------------------------------------------------------------------------------------
# Meshes.
# --------------------------------------------------------------------------------------------------

def geo_content(n, box, periodic):
    """Uniform n x n mesh of the rectangle box = (x0, x1, y0, y1) as .geo file content.

    Element (i, j) has index i + n j, its faces are [left, right, bottom, top], and its points
    [(x_i, y_j), (x_i+1, y_j), (x_i, y_j+1), (x_i+1, y_j+1)]. Boundary faces have the node types
    1 (left), 2 (right), 3 (bottom), 4 (top); for periodic meshes, opposite boundary faces are one
    hypernode (of type 0).
    """
    x0, x1, y0, y1 = box
    xs = np.linspace(x0, x1, n + 1)
    ys = np.linspace(y0, y1, n + 1)
    n_vert = n * n if periodic else (n + 1) * n

    def vertical(i, j):  # face x = x_i between y_j and y_j+1
        return (i % n if periodic else i) + (n if periodic else n + 1) * j

    def horizontal(i, j):  # face y = y_j between x_i and x_i+1
        return n_vert + i + n * (j % n if periodic else j)

    n_hor = n * n if periodic else n * (n + 1)
    lines = ["# Uniform rectangular mesh written by reproducibles_python/zakharov_kuznetsov",
             f"# n = {n}, box = {tuple(float(b) for b in box)}, periodic = {periodic}", "",
             "Space_Dim     = 2;", "HyperEdge_Dim = 2;", "",
             f"N_Points      = {(n + 1) ** 2};", f"N_HyperNodes  = {n_vert + n_hor};",
             f"N_HyperEdges  = {n * n};", "", "POINTS:"]
    lines += [f"{float(xs[i])!r} {float(ys[j])!r}" for j in range(n + 1) for i in range(n + 1)]
    lines += ["", "HYPERNODES_OF_HYPEREDGES:"]
    lines += [f"{vertical(i, j)} {vertical(i + 1, j)} {horizontal(i, j)} {horizontal(i, j + 1)}"
              for j in range(n) for i in range(n)]
    lines += ["", "TYPES_OF_HYPERFACES:"]
    for j in range(n):
        for i in range(n):
            types = [0, 0, 0, 0]
            if not periodic:
                types = [1 if i == 0 else 0, 2 if i == n - 1 else 0,
                         3 if j == 0 else 0, 4 if j == n - 1 else 0]
            lines.append(" ".join(map(str, types)))
    lines += ["", "POINTS_OF_HYPEREDGES:"]
    p = lambda i, j: i + (n + 1) * j  # noqa: E731
    lines += [f"{p(i, j)} {p(i + 1, j)} {p(i, j + 1)} {p(i + 1, j + 1)}"
              for j in range(n) for i in range(n)]
    return "\n".join(lines) + "\n"


def write_geo(directory, n, box, periodic):
    """Write the mesh into directory, named after a hash of its content; return the path."""
    content = geo_content(n, box, periodic)
    digest = hashlib.sha256(content.encode()).hexdigest()[:12]
    os.makedirs(directory, exist_ok=True)
    path = os.path.join(directory, f"zk_mesh_{n}_{digest}.geo")
    if not os.path.isfile(path):
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w") as file:
            file.write(content)
        os.replace(tmp, path)
    return path


def nested_dissection(n, periodic):
    """Geometric nested dissection order of the hypernodes (faces) of geo_content(n, ...).

    The faces on a grid line separate the faces of the elements on both sides, so recursive
    bisection of the element index box along grid lines, with the faces on the cut lines
    numbered last, is a nested dissection of the condensed system (fill O(N log N) instead of
    the O(N^1.5) or worse of general purpose orderings). Boundary faces come first (their rows
    and columns are decoupled); on periodic meshes, the faces on x = x_0 and y = y_0 come last.
    """
    n_vert = n * n if periodic else (n + 1) * n
    vertical = lambda i, j: (i % n if periodic else i) + (n if periodic else n + 1) * j  # noqa
    horizontal = lambda i, j: n_vert + i + n * (j % n if periodic else j)  # noqa

    def interior(i0, i1, j0, j1):
        return ([vertical(i, j) for j in range(j0, j1) for i in range(i0 + 1, i1)]
                + [horizontal(i, j) for j in range(j0 + 1, j1) for i in range(i0, i1)])

    def dissect(i0, i1, j0, j1):
        if (i1 - i0) * (j1 - j0) <= 4:
            return interior(i0, i1, j0, j1)
        if i1 - i0 >= j1 - j0:
            im = (i0 + i1) // 2
            return (dissect(i0, im, j0, j1) + dissect(im, i1, j0, j1)
                    + [vertical(im, j) for j in range(j0, j1)])
        jm = (j0 + j1) // 2
        return (dissect(i0, i1, j0, jm) + dissect(i0, i1, jm, j1)
                + [horizontal(i, jm) for i in range(i0, i1)])

    seam = [vertical(0, j) for j in range(n)] + [horizontal(i, 0) for i in range(n)]
    if periodic:
        order = dissect(0, n, 0, n) + seam
    else:
        boundary = (seam + [vertical(n, j) for j in range(n)]
                    + [horizontal(i, n) for i in range(n)])
        order = boundary + dissect(0, n, 0, n)
    order = np.asarray(order, dtype=np.int64)
    assert np.array_equal(np.sort(order), np.arange(order.size)), "not a permutation"
    return order


def legendre_basis(degree, points):
    """L2-orthonormal Legendre polynomials on [0, 1] (the shape functions of the local solver):
    array [point, i] of sqrt(2 i + 1) P_i(2 x - 1)."""
    points = np.asarray(points, dtype=float)
    return np.stack([math.sqrt(2 * i + 1)
                     * np.polynomial.legendre.legval(2.0 * points - 1.0, [0.0] * i + [1.0])
                     for i in range(degree + 1)], axis=-1)


def project_rectangle(n, degree, box, height, rectangle):
    """Exact L2 projection of height * indicator(rectangle) onto Q_degree on the n x n mesh.

    Returns the coefficients in the order of the state slots: element i + n j, shape function
    phi_a(xi) phi_b(eta) with index a + (degree + 1) b. The datum is a product of functions of x
    and of y, so the projection is a product of one-dimensional projections, which Gauss
    quadrature on the parts of the cells inside the rectangle computes exactly.
    """
    gauss_points, gauss_weights = np.polynomial.legendre.leggauss(degree + 1)

    def factors(lo, hi, inside_lo, inside_hi):  # [cell, a]: integral of phi_a over the inside
        h = (hi - lo) / n
        cell_lo = lo + h * np.arange(n)
        s0 = np.clip((inside_lo - cell_lo) / h, 0.0, 1.0)
        s1 = np.clip((inside_hi - cell_lo) / h, 0.0, 1.0)
        xi = s0[:, None] + (s1 - s0)[:, None] * 0.5 * (gauss_points[None, :] + 1.0)
        weights = 0.5 * (s1 - s0)[:, None] * gauss_weights[None, :]
        return np.einsum("cq,cqa->ca", weights, legendre_basis(degree, xi))

    fx = factors(box[0], box[1], rectangle[0], rectangle[1])
    fy = factors(box[2], box[3], rectangle[2], rectangle[3])
    return height * np.einsum("ia,jb->jiba", fx, fy).ravel()  # [j, i, b, a]


def l2_difference(coarse, fine, n_coarse, n_fine, degree, box, degree_fine=None):
    """L2 norm of the difference of two piecewise polynomials (coefficients as in the state
    slots) on nested uniform meshes, of degree degree on the coarser and degree_fine (default:
    the same) on the finer one, computed exactly on the finer mesh."""
    degree_fine = degree if degree_fine is None else degree_fine
    m = n_fine // n_coarse
    assert m * n_coarse == n_fine, "meshes must be nested"
    nq = max(degree, degree_fine) + 1  # Gauss points: exact for the squared difference
    points, weights = np.polynomial.legendre.leggauss(nq)
    points, weights = 0.5 * (points + 1.0), 0.5 * weights
    phi_fine = legendre_basis(degree_fine, points)
    n1 = degree_fine + 1
    fine = np.asarray(fine).reshape(n_fine, n_fine, n1, n1)
    values_fine = np.einsum("JIba,yb,xa->JIyx", fine, phi_fine, phi_fine)
    sub_points = np.concatenate([(d + points) / m for d in range(m)])
    phi_coarse = legendre_basis(degree, sub_points)
    n1 = degree + 1
    coarse = np.asarray(coarse).reshape(n_coarse, n_coarse, n1, n1)
    values_coarse = np.einsum("jiba,yb,xa->jiyx", coarse, phi_coarse, phi_coarse)
    values_coarse = (values_coarse.reshape(n_coarse, n_coarse, m, nq, m, nq)
                     .transpose(0, 2, 1, 4, 3, 5).reshape(n_fine, n_fine, nq, nq))
    area = (box[1] - box[0]) * (box[3] - box[2]) / n_fine ** 2
    diff_sq = np.einsum("JIyx,y,x->", (values_fine - values_coarse) ** 2, weights, weights)
    return math.sqrt(area * diff_sq)


class SparseLU:
    """LU factors of a sparse matrix in a given symmetric order (scipy's SuperLU)."""

    def __init__(self, matrix, perm):
        self.perm = perm
        permuted = matrix[perm][:, perm].tocsc()
        # Diagonal pivots keep the nested dissection order (row pivoting destroys it); the
        # backward error is checked by the Newton iteration, which converges in any case.
        self.lu = spla.splu(permuted, permc_spec="NATURAL", diag_pivot_thresh=0.0)

    def solve(self, rhs):
        result = np.empty_like(rhs)
        result[self.perm] = self.lu.solve(rhs[self.perm])
        return result


# --------------------------------------------------------------------------------------------------
# Time stepping.
# --------------------------------------------------------------------------------------------------

class NewtonFailure(RuntimeError):
    pass


class Simulation:
    """HDG approximation of one example on an n x n mesh with time step dt.

    Attributes after construction: hdg (the C++ object), x (trace vector), t (time), stats.
    The local solution u_h is the state slot 0 of the C++ object.
    """

    def __init__(self, degree, n, example, dt, scheme="sdirk4", taus=None, mesh_dir=None,
                 newton_tol=1e-10):
        self.degree, self.n, self.example, self.dt, self.scheme = degree, n, example, dt, scheme
        self.taus = dict(TAUS if taus is None else taus)
        self.a, self.b, self.c = (np.array(v, dtype=float) for v in SCHEMES[scheme])
        gamma = self.a[0, 0]
        assert np.allclose(np.diag(self.a), gamma), "equal diagonal entries required"
        info = EXAMPLES[example]
        self.box, self.periodic = info["box"], info["periodic"]
        mesh_dir = mesh_dir or os.path.join(REPO, "output", "zakharov_kuznetsov", "meshes")
        geo = write_geo(mesh_dir, n, self.box, self.periodic)
        t = self.taus
        param = [gamma * dt, t["tau_pu_p"], t["tau_pu_m"], t["tau_pq_m"], t["tau_qu_p"],
                 t["tau_su_p"], t["tau_ru"], t["tau_f0"]]
        self.hdg = solver_class(degree, example)(geo, param)
        self.size = self.hdg.size_of_system()
        self.n_triplets = self.hdg.n_triplets()
        n_dofs = 3 * (degree + 1)  # dofs per face
        nodes = nested_dissection(n, self.periodic)
        self.perm = (nodes[:, None] * n_dofs + np.arange(n_dofs)[None, :]).ravel()
        self.newton_tol = newton_tol
        self.t = 0.0
        self.x = np.asarray(self.hdg.make_initial(np.zeros(self.size), 0.0), dtype=float)
        if "datum" in info:  # exact projection of the rough datum (the parameters give zero)
            datum = info["datum"]
            u0 = project_rectangle(n, degree, self.box, datum["height"], datum["rectangle"])
            for slot in (0, 1):
                self.hdg.set_state(slot, u0)
        # Integral over time of the squared L2 norm of the HDG gradient (q_h, s_h), by the
        # quadrature of the Runge--Kutta method (weights b_i at the stages), and its maximum over
        # the stages; only accumulated if track_gradient is set.
        self.track_gradient = False
        self.gradient_integral, self.gradient_max = 0.0, 0.0
        self.lu = None
        self.history = []  # (stage time, trace) of the last converged stages, for the predictor
        self.stats = {"steps": 0, "newton_iterations": 0, "factorizations": 0,
                      "time_factorize": 0.0, "time_linearize": 0.0, "time_residual": 0.0,
                      "time_solve": 0.0, "max_newton_iterations": 0}
        self._rows = np.empty(self.n_triplets, dtype=np.uint32)
        self._cols = np.empty(self.n_triplets, dtype=np.uint32)
        self._vals = np.empty(self.n_triplets, dtype=float)
        self._r = np.empty(self.size, dtype=float)

    # ---- state ---------------------------------------------------------------------------------

    def u(self):
        """Coefficients of the local solutions (n_hyEdges * n_state_dofs)."""
        return np.asarray(self.hdg.get_state(0))

    def set_u(self, values):
        self.hdg.set_state(0, np.ascontiguousarray(values, dtype=float))

    def error(self):
        """L2 error of u_h against the exact solution at the current time."""
        return self.hdg.errors(self.x, self.t)[0]

    def norms(self):
        """L2 norm and integral of u_h."""
        norm_sq, mass = self.hdg.norms(self.x, self.t)[:2]
        return math.sqrt(norm_sq), mass

    def gradient_sq(self, x, time_):
        """Squared L2 norm of the HDG gradient (q_h, s_h) of the stored local solutions and the
        trace x (consistent after set_data(x, time_), i.e. at the stages)."""
        values = self.hdg.norms(x, time_)
        return values[2] + values[3]

    # ---- Newton's method ---------------------------------------------------------------------

    def _factorize(self, x, time_):
        start = time.perf_counter()
        self.hdg.linearize(x, self._r, self._rows, self._cols, self._vals, time_)
        self.stats["time_linearize"] += time.perf_counter() - start
        start = time.perf_counter()
        keep = self._vals != 0.0
        jac = sp.csc_matrix((self._vals[keep], (self._rows[keep], self._cols[keep])),
                            shape=(self.size, self.size))
        self.lu = SparseLU(jac, self.perm)
        self.stats["time_factorize"] += time.perf_counter() - start
        self.stats["factorizations"] += 1
        return self._r.copy()

    def _residual(self, x, time_):
        start = time.perf_counter()
        self.hdg.residual(x, self._r, time_)
        self.stats["time_residual"] += time.perf_counter() - start
        return self._r.copy()

    def solve_stage(self, x, time_, max_iterations=30):
        """Newton's method for the traces of one implicit stage at time time_.

        The LU factors of the Jacobian are kept and reused (also in later stages and steps) as
        long as the iteration contracts fast; otherwise the Jacobian is factorized anew.
        """
        x = x.copy()
        r = self._residual(x, time_)
        previous = None
        for iteration in range(1, max_iterations + 1):
            if self.lu is None:
                r = self._factorize(x, time_)
            start = time.perf_counter()
            dx = -self.lu.solve(r)
            self.stats["time_solve"] += time.perf_counter() - start
            x += dx
            step = np.max(np.abs(dx))
            if not np.isfinite(step):
                raise NewtonFailure(f"Newton step is not finite at t = {time_}")
            r = self._residual(x, time_)
            self.stats["newton_iterations"] += 1
            if step <= self.newton_tol * (1.0 + np.max(np.abs(x))):
                self.stats["max_newton_iterations"] = max(self.stats["max_newton_iterations"],
                                                          iteration)
                return x
            if previous is not None and step > 0.25 * previous:
                self.lu = None  # slow contraction: refresh the Jacobian
            previous = step
        raise NewtonFailure(f"Newton's method did not converge at t = {time_} (step {step:.3e})")

    def predict(self, time_):
        """Starting value of Newton's method at a stage time: polynomial extrapolation (degree
        up to two) of the traces of the last converged stages."""
        points = []
        for t_k, x_k in reversed(self.history):
            if all(abs(t_k - t_j) > 1e-12 for t_j, _ in points):
                points.append((t_k, x_k))
            if len(points) == 3:
                break
        if not points:
            return self.x.copy()
        guess = np.zeros_like(points[0][1])
        for k, (t_k, x_k) in enumerate(points):
            weight = 1.0
            for j, (t_j, _) in enumerate(points):
                if j != k:
                    weight *= (time_ - t_j) / (t_k - t_j)
            guess += weight * x_k
        return guess

    # ---- time steps ----------------------------------------------------------------------------

    def step(self):
        """One step of the Runge--Kutta method from self.t to self.t + dt."""
        dt, a, b, c = self.dt, self.a, self.b, self.c
        gamma = a[0, 0]
        u_n = self.u()
        slopes = []
        x = self.x
        for i in range(len(b)):
            z = u_n + dt * sum(a[i, j] * slopes[j] for j in range(i))
            self.hdg.set_state(1, np.ascontiguousarray(z))
            stage_time = self.t + c[i] * dt
            iterations = self.stats["newton_iterations"]
            x = self.solve_stage(self.predict(stage_time), stage_time)
            if self.stats["newton_iterations"] - iterations > 6:
                self.lu = None  # many iterations: the next stage starts with a fresh Jacobian
            self.history = (self.history + [(stage_time, x)])[-3:]
            self.hdg.set_data(x, stage_time)
            if self.track_gradient:
                gradient_sq = self.gradient_sq(x, stage_time)
                self.gradient_integral += dt * b[i] * gradient_sq
                self.gradient_max = max(self.gradient_max, gradient_sq)
            slopes.append((self.u() - z) / (gamma * dt))
        u_new = u_n + dt * sum(b[i] * slopes[i] for i in range(len(b)))
        self.set_u(u_new)
        self.x = x
        self.t += dt
        self.stats["steps"] += 1

    def run(self, final_time, callback=None):
        """Time steps up to final_time; callback(sim) after every step."""
        n_steps = int(round((final_time - self.t) / self.dt))
        assert abs(self.t + n_steps * self.dt - final_time) < 1e-9 * max(1.0, final_time), \
            "final_time must be a multiple of dt"
        for _ in range(n_steps):
            self.step()
            if callback is not None:
                callback(self)

    # ---- evaluation ----------------------------------------------------------------------------

    def values_on_grid(self, n_sub=4, abscissas=None):
        """u_h at n_sub x n_sub points per element: the abscissas in [0, 1] (default: cell
        centered, (i + 1/2) / n_sub) in both directions.

        Returns X, Y, U as (n n_sub) x (n n_sub) arrays, rows along y.
        """
        if abscissas is None:
            abscissas = (np.arange(n_sub) + 0.5) / n_sub
        abscissas = [float(a) for a in abscissas]
        n_sub = len(abscissas)
        values = np.asarray(self.hdg.solution_values(abscissas))
        points = np.asarray(self.hdg.bulk_points(abscissas)).reshape(-1, 2)
        n, m = self.n, n_sub
        # element e = i + n j, point px + m py
        values = values.reshape(n, n, m, m)            # [j, i, py, px]
        points = points.reshape(n, n, m, m, 2)
        grid = lambda arr: arr.transpose(0, 2, 1, 3).reshape(n * m, n * m)  # noqa: E731
        return grid(points[..., 0]), grid(points[..., 1]), grid(values)
