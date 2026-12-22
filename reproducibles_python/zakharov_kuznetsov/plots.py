#!/usr/bin/env python3
"""Tables and figures of the Zakharov--Kuznetsov experiments from the results of run_experiments.

    python3 reproducibles_python/zakharov_kuznetsov/plots.py [--results DIR]

Writes into the results directory:
  table_convergence_<example>.tex   body of the convergence table (errors and rates)
  convergence.pdf                   L2 errors at the final time over h, both examples
  propagation_<example>.pdf         snapshots of u_h
  solitons_profiles.pdf             u_h and u along y = 0 at t = 0, 1, 2
  solitons_xt.pdf                   u_h along y = 0 over x and t (waterfall plot)
  table_rough_errors_t0.tex         Example 3: projection errors of the datum and rates
  table_rough_errors_T.tex          Example 3: errors at T (against the reference) and rates
  table_rough_smoothing.tex         Example 3: time integral of ||(q_h, s_h)||^2, homogeneous
                                    and periodic boundary conditions
  rough_snapshots.pdf               Example 3: snapshots of u_h
"""

import argparse
import glob
import json
import logging
import math
import os
import re

import numpy as np

import matplotlib  # noqa: E402
import matplotlib.ticker  # noqa: E402

matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)  # old timestamps in the CM fonts
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))

# Categorical colors in fixed order (degree 1, 2, 3), each with its own marker. Degree 0 (only in
# Example 3, beside degrees 1 and 2) is a dark neutral: the next palette slot (yellow) cannot be
# told apart from orange (degree 2) under color vision deficiencies.
DEGREE_STYLE = {0: ("#3d3d3d", "D"), 1: ("#257de0", "o"), 2: ("#f47230", "s"),
                3: ("#00b894", "^")}
TEXT = "#1f1f1f"
MUTED = "#6b6b6b"
GRID = "#e3e3e3"
# Sequential one-hue ramp (light to dark blue) for u >= 0.
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "blues", ["#f4f8fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac",
              "#0e3d7e"])
# Diverging ramp for signed u: red (u < 0) and blue (u > 0) arms of equal length around a neutral
# gray midpoint.
DIVERGING = LinearSegmentedColormap.from_list(
    "red_blue", ["#7a1416", "#b52a2b", "#ec4647", "#f6b0a8", "#efefef", "#9dc8f7", "#338ced",
                 "#1757ac", "#0e3d7e"])
BOX_TICKS = {"cnoidal": ([-math.pi, 0.0, math.pi], [r"$-\pi$", "$0$", r"$\pi$"]),
             "solitons": ([-10.0, 0.0, 10.0], ["$-10$", "$0$", "$10$"]),
             "rough": ([-10.0, 0.0, 10.0], ["$-10$", "$0$", "$10$"])}
TITLES = {"cnoidal": "Example 1 (periodic traveling wave, $T=1$)",
          "solitons": "Example 2 (two line solitons, $T=2$)"}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.edgecolor": MUTED,
    "axes.labelcolor": TEXT, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": TEXT,
    "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02, "pdf.fonttype": 42, "font.family": "serif",
    "mathtext.fontset": "cm",
})


def two_solitons(x, y, t):
    """Exact solution of Example 2 (numpy)."""
    X, S = x + y, 2.0 * (t - 1.0)
    a = 3.0 + 4.0 * np.cosh(X - S) + np.cosh(2.0 * X - 8.0 * S)
    b = 3.0 * np.cosh(0.5 * (X - 7.0 * S)) + np.cosh(0.5 * (3.0 * X - 9.0 * S))
    return 36.0 * a / b ** 2


# --------------------------------------------------------------------------------------------------
# Convergence.
# --------------------------------------------------------------------------------------------------

def load_convergence(results):
    runs = []
    for path in sorted(glob.glob(os.path.join(results, "convergence_*.json"))):
        with open(path) as file:
            runs.append(json.load(file))
    data = {}
    for run in runs:
        data.setdefault(run["example"], {}).setdefault(run["degree"], []).append(run)
    for example in data:
        for degree in data[example]:
            data[example][degree].sort(key=lambda r: r["n"])
    return data


def rates(errors, hs):
    return [None] + [math.log(errors[i - 1] / errors[i]) / math.log(hs[i - 1] / hs[i])
                     for i in range(1, len(errors))]


def write_table(example, by_degree, path, key="error"):
    """Rows: meshes; columns: error and rate for every degree."""
    degrees = sorted(by_degree)
    meshes = sorted({r["n"] for d in degrees for r in by_degree[d]})
    lines = []
    for n in meshes:
        cells = [f"${n}$"]
        for d in degrees:
            runs = by_degree[d]
            ns = [r["n"] for r in runs]
            if n not in ns:  # not computed for this degree: empty cells
                cells += ["", ""]
                continue
            i = ns.index(n)
            errs = [r[key] for r in runs]
            rate = rates(errs, [r["h"] for r in runs])[i]
            cells += [f"{errs[i]:.2e}".replace("e-0", "e-").replace("e+0", "e+"),
                      "--" if rate is None else f"{rate:.2f}"]
        lines.append(" & ".join(cells) + r" \\")
    with open(path, "w") as file:
        file.write("% N & error & rate for every degree (generated by plots.py)\n")
        file.write("\n".join(lines) + "\n")


def plot_convergence(data, path):
    examples = [e for e in ("cnoidal", "solitons") if e in data]
    fig, axes = plt.subplots(1, len(examples), figsize=(6.3, 2.7), squeeze=False)
    for ax, example in zip(axes[0], examples):
        for degree in sorted(data[example]):
            runs = data[example][degree]
            hs = np.array([r["h"] for r in runs])
            errs = np.array([r["error"] for r in runs])
            color, marker = DEGREE_STYLE[degree]
            ax.loglog(hs, errs, color=color, marker=marker, markersize=4.5, linewidth=1.5,
                      label=f"$k={degree}$", zorder=3)
            # reference slope h^(k+1) below the finest point, over the two finest meshes
            h_ref = np.array([hs.min(), hs.min() * 2.0])
            ax.loglog(h_ref, errs.min() * 0.45 * (h_ref / hs.min()) ** (degree + 1),
                      color=MUTED, linewidth=0.8, linestyle="--", zorder=2)
            ax.annotate(f"$h^{{{degree + 1}}}$", (h_ref[1], errs.min() * 0.45 * 2 ** (degree + 1)),
                        textcoords="offset points", xytext=(3, -2), color=MUTED, fontsize=7)
        all_h = sorted({r["h"] for runs in data[example].values() for r in runs})
        ax.set_xticks(all_h)
        ax.set_xticklabels([f"{h:.2g}" for h in all_h])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel("$h$")
        ax.set_title(TITLES[example], loc="left")
        ax.grid(True, which="major", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    axes[0][0].set_ylabel(r"$\|u(T)-u_h(T)\|_{L^2(\Omega)}$")
    axes[0][0].legend(frameon=False, loc="lower right")
    fig.tight_layout(w_pad=1.5)
    fig.savefig(path)
    plt.close(fig)


# --------------------------------------------------------------------------------------------------
# Propagation.
# --------------------------------------------------------------------------------------------------

def snapshot_keys(npz):
    return sorted((float(k[2:]), k) for k in npz.files if k.startswith("u_"))


def plot_snapshots(npz, example, path):
    snaps = snapshot_keys(npz)
    x, y = npz["x"], npz["y"]
    vmax = max(float(np.max(npz[k])) for _, k in snaps)
    vmin = min(0.0, min(float(np.min(npz[k])) for _, k in snaps))
    fig, axes = plt.subplots(1, len(snaps), figsize=(6.3, 6.3 / len(snaps) + 0.55),
                             squeeze=False)
    for ax, (t, key) in zip(axes[0], snaps):
        mesh = ax.pcolormesh(x, y, npz[key], cmap=SEQUENTIAL, vmin=vmin, vmax=vmax,
                             shading="nearest", rasterized=True)
        ax.set_aspect("equal")
        ax.set_title(f"$t={t:g}$")
        ends, labels = BOX_TICKS[example]
        if ax is axes[0][0]:  # the domain is the same in all panels
            ax.set_xticks(ends, labels)
            ax.set_yticks(ends, labels)
        else:
            ax.set_xticks([])
            ax.set_yticks([])
        ax.tick_params(length=2, pad=1, labelsize=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
    cbar = fig.colorbar(mesh, ax=axes[0].tolist(), fraction=0.025, pad=0.02)
    cbar.ax.tick_params(labelsize=7)
    cbar.set_label("$u_h$")
    fig.savefig(path, dpi=300)
    plt.close(fig)


def plot_soliton_profiles(npz, path, times=(0.0, 1.0, 2.0)):
    """u_h along y = 0 (from the stored profiles) and the exact solution."""
    profile_times, profiles = npz["profile_times"], npz["profiles"]
    x = npz["profile_x"]
    fine = np.linspace(x.min(), x.max(), 2001)
    fig, axes = plt.subplots(1, len(times), figsize=(6.3, 1.9), sharey=True, squeeze=False)
    for ax, t in zip(axes[0], times):
        i = int(np.argmin(np.abs(profile_times - t)))
        ax.plot(fine, two_solitons(fine, 0.0, t), color=MUTED, linewidth=2.6, alpha=0.45,
                label="exact", solid_capstyle="round")
        ax.plot(x, profiles[i], color=DEGREE_STYLE[1][0], linewidth=1.0, label="HDG")
        ax.set_title(f"$t={profile_times[i]:g}$")
        ax.set_xlabel("$x$")
        ax.grid(True, color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    axes[0][0].set_ylabel("$u(x,0,t)$")
    axes[0][0].legend(frameon=False, loc="upper right")
    fig.tight_layout(w_pad=0.8)
    fig.savefig(path)
    plt.close(fig)


def plot_xt(npz, path, every=0.1, scale=60.0):
    """Waterfall plot: u_h(x, 0, t) / scale + t for t = 0, every, 2 every, ... (hidden lines)."""
    profile_times, profiles = npz["profile_times"], npz["profiles"]
    x = npz["profile_x"]
    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    rows = [i for i, t in enumerate(profile_times)
            if abs(t / every - round(t / every)) < 1e-6]
    for z, i in enumerate(reversed(rows)):  # back to front
        t, curve = profile_times[i], profile_times[i] + profiles[i] / scale
        ax.fill_between(x, t, curve, color="white", zorder=2 * z, linewidth=0)
        ax.plot(x, curve, color=DEGREE_STYLE[1][0], linewidth=0.9, zorder=2 * z + 1)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$t$")
    ax.set_xlim(x.min(), x.max())
    ax.set_xticks([-10, -5, 0, 5, 10])
    ax.set_yticks(np.arange(0.0, float(profile_times[-1]) + 1e-9, 0.5))
    ax.spines["left"].set_bounds(0.0, float(profile_times[-1]))
    fig.savefig(path)
    plt.close(fig)


# --------------------------------------------------------------------------------------------------
# Example 3: L2 initial datum.
# --------------------------------------------------------------------------------------------------

def load_rough(results):
    """Runs {example: {degree: [runs by n]}} and errors {degree: [records by n]}."""
    runs, errors = {}, {}
    for path in sorted(glob.glob(os.path.join(results, "rough*.json"))):
        name = os.path.basename(path)[:-5]
        with open(path) as file:
            record = json.load(file)
        if re.fullmatch(r"rough(_periodic)?_p\d+_n\d+", name):
            runs.setdefault(record["example"], {}).setdefault(record["degree"], []).append(record)
        elif re.fullmatch(r"rough_error_p\d+_n\d+", name):
            errors.setdefault(record["degree"], []).append(record)
    for by_degree in list(runs.values()) + [errors]:
        for records in by_degree.values():
            records.sort(key=lambda r: r["n"])
    return runs, errors


def write_rough_smoothing_table(runs, path):
    """Rows: meshes; for every degree the integral over time of ||(q_h, s_h)||^2 with homogeneous
    and with periodic boundary conditions."""
    examples = [e for e in ("rough", "rough_periodic") if e in runs]
    degrees = sorted({d for e in examples for d in runs[e]})
    meshes = sorted({r["n"] for e in examples for d in runs[e] for r in runs[e][d]})
    lines = []
    for n in meshes:
        cells = [f"${n}$"]
        for d in degrees:
            for e in examples:
                match = [r for r in runs[e].get(d, []) if r["n"] == n]
                cells.append(f"{match[0]['gradient_integral']:.1f}" if match else "")
        lines.append(" & ".join(cells) + r" \\")
    with open(path, "w") as file:
        file.write("% N & int_0^T ||G_h||^2 (" + ", ".join(examples) + ") for every degree "
                   "(generated by plots.py)\n")
        file.write("\n".join(lines) + "\n")


def legendre_values(degree, points):
    """L2-orthonormal Legendre polynomials on [0, 1] (the shape functions), [point, i]."""
    points = np.asarray(points, dtype=float)
    return np.stack([math.sqrt(2 * i + 1)
                     * np.polynomial.legendre.legval(2.0 * points - 1.0, [0.0] * i + [1.0])
                     for i in range(degree + 1)], axis=-1)


def plot_rough_snapshots(npz, degree, n, path, times=(0.0, 0.25, 0.5, 1.0), n_sub=2):
    """u_h at n_sub x n_sub cell-centered points per element (diverging colors, u = 0 gray)."""
    phi = legendre_values(degree, (np.arange(n_sub) + 0.5) / n_sub)
    n1 = degree + 1
    centers = -10.0 + 20.0 * (np.arange(n * n_sub) + 0.5) / (n * n_sub)
    fields = []
    for t in times:
        i = int(np.argmin(np.abs(npz["times"] - t)))
        coefficients = npz["coefficients"][i].reshape(n, n, n1, n1)
        values = np.einsum("jiba,yb,xa->jyix", coefficients, phi, phi)
        fields.append((float(npz["times"][i]), values.reshape(n * n_sub, n * n_sub)))
    vmax = max(float(np.max(np.abs(f))) for _, f in fields)
    fig, axes = plt.subplots(1, len(fields), figsize=(6.3, 6.3 / len(fields) + 0.55),
                             squeeze=False)
    for ax, (t, field) in zip(axes[0], fields):
        mesh = ax.pcolormesh(centers, centers, field, cmap=DIVERGING, vmin=-vmax, vmax=vmax,
                             shading="nearest", rasterized=True)
        ax.set_aspect("equal")
        ax.set_title(f"$t={t:g}$")
        if ax is axes[0][0]:
            ax.set_xticks(*BOX_TICKS["rough"])
            ax.set_yticks(*BOX_TICKS["rough"])
        else:
            ax.set_xticks([])
            ax.set_yticks([])
        ax.tick_params(length=2, pad=1, labelsize=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
    cbar = fig.colorbar(mesh, ax=axes[0].tolist(), fraction=0.025, pad=0.02)
    cbar.ax.tick_params(labelsize=7)
    cbar.set_label("$u_h$")
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=os.path.join(REPO, "output", "zakharov_kuznetsov",
                                                          "results"))
    opt = parser.parse_args(argv)
    data = load_convergence(opt.results)
    for example, by_degree in data.items():
        write_table(example, by_degree,
                    os.path.join(opt.results, f"table_convergence_{example}.tex"))
        if example == "solitons" and all("error_t1" in r for d in by_degree.values() for r in d):
            write_table(example, by_degree,
                        os.path.join(opt.results, "table_convergence_solitons_t1.tex"),
                        key="error_t1")
    if data:
        plot_convergence(data, os.path.join(opt.results, "convergence.pdf"))
    for example in ("cnoidal", "solitons"):
        path = os.path.join(opt.results, f"propagation_{example}.npz")
        if not os.path.isfile(path):
            continue
        npz = np.load(path)
        plot_snapshots(npz, example, os.path.join(opt.results, f"propagation_{example}.pdf"))
        if example == "solitons":
            plot_soliton_profiles(npz, os.path.join(opt.results, "solitons_profiles.pdf"))
            plot_xt(npz, os.path.join(opt.results, "solitons_xt.pdf"))
    runs, errors = load_rough(opt.results)
    if "rough" in runs:  # projection errors of all runs, including the reference
        write_table("rough", runs["rough"], os.path.join(opt.results, "table_rough_errors_t0.tex"),
                    key="projection_error")
    if errors:
        write_table("rough", errors, os.path.join(opt.results, "table_rough_errors_T.tex"),
                    key="error_final")
    if runs:
        write_rough_smoothing_table(runs, os.path.join(opt.results, "table_rough_smoothing.tex"))
    # snapshots of the finest run of the highest degree with stored solutions
    stored = []
    for name in os.listdir(opt.results):
        match = re.fullmatch(r"rough_p(\d+)_n(\d+)\.npz", name)
        if match:
            stored.append((int(match[1]), int(match[2]), name))
    if stored:
        degree, n, name = max(stored)
        plot_rough_snapshots(np.load(os.path.join(opt.results, name)), degree, n,
                             os.path.join(opt.results, "rough_snapshots.pdf"))
    print(f"tables and figures written to {opt.results}")


if __name__ == "__main__":
    main()
