"""Plot the generalized robustness of Wigner negativity for states with at most one photon.

Run python single_rail_robustness.py [figure.pdf]. Requires NumPy and Matplotlib.
The two figures are written as separate pages of a vector PDF.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np


def robust_excess(p, c):
    """Compute the full-space generalized robustness minus one."""
    p, c = np.broadcast_arrays(np.asarray(p, dtype=float), np.asarray(c, dtype=float))
    physical = (p >= 0) & (p <= 1) & (c >= 0) & (c*c <= p*(1-p)+2e-15)
    delta = c*c - p*(1-2*p)
    negative = physical & (p > 0) & (delta > 0)
    result = np.zeros_like(p)
    # A phase rotation makes the off-diagonal entry real and nonnegative.
    # At fixed |alpha|=r the Wigner function takes its smallest value at alpha=-r.
    # On its negative interval, log(-W) is strictly concave. The unique maximum is between
    # the left zero (or the origin) and the point where the quadratic factor is smallest.
    pp, cc = p[negative], c[negative]
    lo = np.maximum(0, (cc-np.sqrt(delta[negative]))/(2*pp))
    hi = cc/(2*pp)
    for _ in range(52):
        r = (lo+hi)/2
        derivative = -cc+(4*pp-1)*r+4*cc*r*r-4*pp*r**3
        lo = np.where(derivative < 0, r, lo)
        hi = np.where(derivative < 0, hi, r)
    r = (lo+hi)/2
    result[negative] = np.exp(-2*r*r) * (2*pp-1+4*cc*r-4*pp*r*r)
    return np.ma.array(result, mask=~physical)


def make_figure(output_path):
    ink = "#273440"
    blue = "#205D80"
    orange = "#B54D24"
    slate = "#67737D"
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "TeX Gyre Termes",
                       "Nimbus Roman", "STIXGeneral"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "serif", "mathtext.it": "serif:italic",
        "mathtext.bf": "serif:bold", "mathtext.cal": "cmsy10",
        "mathtext.fallback": "stix", "pdf.fonttype": 42,
        "font.size": 8.4, "axes.labelsize": 8.8,
        "xtick.labelsize": 7.7, "ytick.labelsize": 7.7,
        "text.color": ink, "axes.edgecolor": ink, "axes.labelcolor": ink,
        "xtick.color": ink, "ytick.color": ink,
        "axes.linewidth": 0.68, "axes.labelpad": 3.0,
        "xtick.major.size": 2.8, "ytick.major.size": 2.8,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "lines.solid_capstyle": "round", "lines.dash_capstyle": "butt",
    })
    robustness_figure = plt.figure(figsize=(3.10, 2.22))
    parity_figure = plt.figure(figsize=(3.10, 2.05))
    robustness_axes = robustness_figure.add_axes([0.157, 0.357, 0.805, 0.605])
    parity_axes = parity_figure.add_axes([0.157, 0.292, 0.805, 0.670])
    for ax in (robustness_axes, parity_axes):
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(0.68)
        ax.tick_params(direction="in", top=True, right=True, pad=3.1,
                       labeltop=False, labelright=False)

    # Sampling the physical boundary by angle resolves it near p=0 and p=1.
    angle = np.linspace(0, np.pi, 241)
    population = np.sin(angle / 2)**2
    fraction = np.linspace(0, 1, 101)
    population_grid, fraction_grid = np.meshgrid(population, fraction)
    coherence = np.sqrt(population_grid * (1 - population_grid)) * fraction_grid
    robustness = 1 + robust_excess(population_grid, coherence)
    cmap = LinearSegmentedColormap.from_list(
        "robustness", ["#EAF3F7", "#BCD8E6", "#82B3CA", "#477F9F", "#204862"])
    # Gouraud shading gives a continuous vector color field in the PDF.
    robustness_axes.pcolormesh(population_grid, 2 * coherence, robustness,
                               shading="gouraud", cmap=cmap, vmin=1, vmax=2,
                               edgecolors="none", rasterized=False)
    robustness_axes.contour(population_grid, 2 * coherence, robustness,
                            levels=[1.1, 1.4, 1.7],
                            colors=["#718FA3", "#F4F8FA", "#F4F8FA"], linewidths=0.52)

    p_free = 0.5 * population
    free_boundary = 2 * np.sqrt(p_free * (1 - 2 * p_free))
    robustness_axes.fill_between(p_free, 0, free_boundary, color=cmap(0.0),
                                 edgecolor="none", zorder=3)
    robustness_axes.plot(p_free, free_boundary, color="#45677A", lw=0.95,
                         ls=(0, (3.1, 1.8)), zorder=4)
    robustness_axes.plot(population, np.sin(angle), color="#294955", lw=0.85, zorder=5)
    robustness_axes.text(0.227, 0.280, r"$\rho\in\mathcal{D}_{+}$",
                         ha="center", va="center", zorder=5)
    robustness_axes.text(0.227, 0.157, r"$R_{\mathcal{F}}=1$",
                         ha="center", va="center", fontsize=7.7, zorder=5)
    robustness_axes.scatter([1/3], [2*np.sqrt(2)/3], s=23, facecolor=orange,
                            edgecolor="white", linewidth=0.7, zorder=6)
    robustness_axes.set(xlim=(0, 1), ylim=(0, 1.045), xlabel=r"One-photon probability $p$",
                        ylabel=r"Coherence $2|\rho_{01}|$")
    ticks = [0, 0.25, 0.5, 0.75, 1]
    tick_labels = ["0", "0.25", "0.5", "0.75", "1"]
    robustness_axes.set_xticks(ticks, tick_labels)
    robustness_axes.set_yticks(ticks, tick_labels)

    color_axes = robustness_figure.add_axes([0.190, 0.141, 0.739, 0.024])
    bar = robustness_figure.colorbar(
        plt.cm.ScalarMappable(norm=Normalize(1, 2), cmap=cmap),
        cax=color_axes, orientation="horizontal",
    )
    bar.set_ticks([1, 1.25, 1.5, 1.75, 2],
                  labels=["1", "1.25", "1.5", "1.75", "2"])
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor("face")
    bar.outline.set_linewidth(0.45)
    bar.ax.tick_params(direction="out", length=1.8, width=0.5, pad=1.8,
                       labelsize=7.4)
    bar.set_label(r"Generalized robustness $R_{\mathcal{F}}$",
                  fontsize=8.1, labelpad=0.6)

    # Parity along the real displacement axis, including the exact minimum.
    alpha_star = -0.5
    alpha_re = np.unique(np.append(np.linspace(-1.7, 0.19, 721), alpha_star))
    mu = 2 * (np.sqrt(2) - 1) / (3 * np.sqrt(np.e))
    parity_input = (np.exp(-2 * alpha_re**2)
                    * (1 + 4 * np.sqrt(2) * alpha_re + 4 * alpha_re**2) / 3)
    parity_noise = mu * np.exp(-2 * (alpha_re - alpha_star)**2)
    parity_output = (parity_input + parity_noise) / (1 + mu)

    parity_axes.fill_between(alpha_re, parity_input, 0, where=parity_input < 0,
                             interpolate=True, color="#FAE9E1", edgecolor="none", zorder=0)
    parity_axes.axhline(0, color="#8B969D", lw=0.58, zorder=1)
    parity_axes.axvline(alpha_star, color="#ABB5BB", lw=0.55,
                        ls=(0, (1.2, 2.0)), zorder=1)
    parity_axes.plot(alpha_re, parity_input, color=orange, lw=1.45,
                     label=r"Input $\rho$")
    parity_axes.plot(alpha_re, parity_noise, color=slate, lw=1.20,
                     ls=(0, (3.4, 2.0)), label=r"Noise $\mu\tau$")
    parity_axes.plot(alpha_re, parity_output, color=blue, lw=1.48,
                     ls=(0, (6.0, 1.2, 1.2, 1.2)), label=r"Output $\sigma_{\mathrm{opt}}$")
    parity_axes.plot(alpha_star, -mu, marker="o", ms=4.5, mfc=orange, mec="white",
                     mew=0.6, linestyle="none", zorder=5)
    parity_axes.plot(alpha_star, 0, marker="D", ms=4.4, mfc="white", mec=blue,
                     mew=1.0, linestyle="none", zorder=5)
    parity_axes.annotate(r"$-\mu$", (alpha_star, -mu), xytext=(-11, -2.0),
                         textcoords="offset points", color=orange, ha="right",
                         va="center", fontsize=8.0)
    parity_axes.set(xlim=(alpha_re[0], alpha_re[-1]), ylim=(-0.245, 0.75),
                    xlabel=r"$\mathrm{Re}\,\alpha$ at $\mathrm{Im}\,\alpha=0$",
                    ylabel="Displaced-parity expectation")
    parity_axes.set_xticks([-1.5, -1, -0.5, 0], labels=["−1.5", "−1", "−0.5", "0"])
    parity_axes.set_yticks([-0.2, 0, 0.2, 0.4, 0.6],
                           labels=["−0.2", "0", "0.2", "0.4", "0.6"])
    handles, labels = parity_axes.get_legend_handles_labels()
    parity_figure.legend(handles, labels, loc="center", bbox_to_anchor=(0.5595, 0.088),
                         ncols=3, fontsize=7.7, frameon=False, handlelength=2.05,
                         handletextpad=0.33, columnspacing=0.68, borderaxespad=0)

    # Check the values represented by the map, curves, and highlighted points.
    assert np.isclose(float(robust_excess(1/3, np.sqrt(2)/3)), mu, atol=3e-14)
    p = np.linspace(0, 1, 33)
    assert np.allclose(robust_excess(p, 0), np.maximum(0, 2*p-1), atol=1e-14)
    at_minimum = np.flatnonzero(alpha_re == alpha_star)[0]
    assert np.allclose([parity_input[at_minimum], parity_noise[at_minimum],
                        parity_output[at_minimum]], [-mu, mu, 0], atol=3e-14)
    assert parity_output.min() >= -1e-13
    metadata = {"Title": "Generalized robustness for states with at most one photon"}
    with PdfPages(output_path, metadata=metadata) as pdf:
        pdf.savefig(robustness_figure, facecolor="white")
        pdf.savefig(parity_figure, facecolor="white")
    plt.close(robustness_figure)
    plt.close(parity_figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,nargs="?",default=Path(__file__).with_suffix(".pdf"))
    make_figure(parser.parse_args().output)
