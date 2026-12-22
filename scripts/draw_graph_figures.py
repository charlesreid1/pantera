"""Draw the figures on the Graphs guide page into docs/img/."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch

import pantera as pt

OUT = Path(__file__).resolve().parent.parent / "docs" / "img"
ORANGE, BLUE, GRAY = "#f47230", "#257de0", "0.55"


def burning_methane():
    """GRI 3.0 methane-air at constant pressure from 1500 K, stopped at 1600 K, as on the Graphs page."""
    gas = pt.Solution("gri30.yaml")
    gas.TPX = 1500.0, pt.one_atm, "CH4:1, O2:2, N2:7.52"
    reactor = pt.IdealGasConstPressureReactor(gas, clone=False)
    net = pt.ReactorNet([reactor])
    while reactor.T < 1600.0:
        net.step()
    return gas


def node(ax, xy, label, size, color):
    ax.scatter(*xy, s=size, color=color, zorder=3, edgecolors="white", linewidths=1.5)
    ax.annotate(label, xy, ha="center", va="center", fontsize=8, zorder=4, color="white",
                fontweight="bold")


def species_figure(path):
    gas = pt.subset_mechanism("SanDiego.yaml", ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2"])
    g = pt.graphs.species_graph(gas)
    between = pt.graphs.betweenness(g)
    angles = np.linspace(np.pi / 2, np.pi / 2 - 2 * np.pi, len(g.names), endpoint=False)
    pos = {n: (np.cos(a), np.sin(a)) for n, a in zip(g.names, angles)}
    links = g.weights + g.weights.T
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    for i, j in zip(*np.triu_indices(len(g.names), 1)):
        if links[i, j]:
            (x1, y1), (x2, y2) = pos[g.names[i]], pos[g.names[j]]
            ax.plot([x1, x2], [y1, y2], color=GRAY, lw=0.8 * links[i, j], alpha=0.6, zorder=1)
    for n in g.names:
        isolated = pt.graphs.degree(g)[n] == (0, 0)
        node(ax, pos[n], n, 900 + 12000 * between[n], "0.8" if isolated else ORANGE)
    ax.set_title("Hydrogen-oxygen species graph\nline width: reactions linking a pair; node size: betweenness",
                 fontsize=10)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.margins(0.12)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def flux_figure(gas, path, keep=0.01):
    flux = pt.graphs.flux_graph(gas, "C")
    W = np.where(flux.weights >= keep * flux.weights.max(), flux.weights, 0.0)
    strong = pt.graphs.Graph(flux.names, W)
    names = pt.graphs.reachable(strong, ["CH4"], keep * flux.weights.max())
    # Column = longest chain of strong edges from CH4, capped for cycles
    layer = dict.fromkeys(names, 0)
    for _ in names:
        for a, b, _w in strong.subgraph(names).edges():
            layer[b] = max(layer[b], min(layer[a] + 1, len(names)))
    rank = pt.graphs.pagerank(flux)
    size = {n: 1100 + 9000 * rank[n] for n in names}
    pos = {}
    for k in sorted(set(layer.values())):
        # One-carbon species above, two-carbon species below
        col = sorted((n for n in names if layer[n] == k), key=lambda n: (gas.n_atoms(n, "C"), -rank[n]))
        for y, n in zip(np.arange(len(col)) - (len(col) - 1) / 2, col):
            pos[n] = (k, -y + (0.6 if gas.n_atoms(n, "C") == 1 else -0.6))
    fig, ax = plt.subplots(figsize=(10, 4.8))
    wmax = W.max()
    for a, b, w in strong.subgraph(names).edges():
        ax.add_patch(FancyArrowPatch(pos[a], pos[b], arrowstyle="->", mutation_scale=14,
                                     lw=0.5 + 6 * w / wmax, color="#7fb2ee",
                                     connectionstyle="arc3,rad=0.2", zorder=2,
                                     shrinkA=np.sqrt(size[a]) / 2 + 2, shrinkB=np.sqrt(size[b]) / 2 + 2))
    for n in names:
        node(ax, pos[n], n, size[n], ORANGE)
    ax.set_title("Carbon flux in burning methane at 1600 K, edges above 1% of the largest\n"
                 "arrow width: carbon flux; node size: PageRank", fontsize=10)
    ax.axis("off")
    ax.margins(0.08)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def drgep_figure(gas, path, threshold=0.1, top=24):
    drg = pt.graphs.drg_graph(gas)
    kept_drg = set(pt.graphs.reachable(drg, ["CH4", "O2"], threshold))
    coeff = pt.graphs.strongest_paths(pt.graphs.drgep_graph(gas), ["CH4", "O2"])
    names = sorted(coeff, key=coeff.get, reverse=True)[:top]
    fig, ax = plt.subplots(figsize=(9, 4.2))
    colors = [ORANGE if n in kept_drg else "0.8" for n in names]
    ax.bar(range(len(names)), [coeff[n] for n in names], color=colors)
    ax.axhline(threshold, color="0.2", ls="--", lw=1)
    ax.annotate(f"threshold {threshold}", (len(names) - 0.5, threshold), xytext=(0, 4),
                textcoords="offset points", ha="right", fontsize=9)
    ax.set_xticks(range(len(names)), names, rotation=60, fontsize=8)
    ax.set_yscale("log")
    ax.set_ylabel("DRGEP coefficient R from CH4 and O2")
    ax.set_title(f"DRG keeps the orange species at r ≥ {threshold}; "
                 f"DRGEP keeps the bars above the dashed line", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    gas = burning_methane()
    species_figure(OUT / "graphs-species.png")
    flux_figure(gas, OUT / "graphs-carbon-flux.png")
    drgep_figure(gas, OUT / "graphs-drg-drgep.png")
