"""
Methane steam reforming, water-gas shift, and methanation over Ni/MgAl2O4 in an isothermal packed bed,
after Xu and Froment (1989), Figs. 2-5, with the paper's rate equations as a Cantera mechanism file.
"""

import numpy as np

import pantera as pt

MECHANISM = "xu_froment_1989.yaml"
# Total pressure of all four figures [bar]
P = 10.0
# Runs of the paper: feed, key species of W/F and the conversions, catalyst activity. The methanation
# runs had 1.225 times the catalyst activity of the steam reforming runs.
RUNS = {
    "steam reforming": ("CH4:1, H2O:3, H2:1.25", "CH4", 1.0),
    "methanation": ("CO2:1, H2:1", "CO2", 1.225),
}
# Space times of the model curves, W/F [g_cat h/mol]
SPACE_TIMES = np.linspace(0.0, 0.5, 51)
# Points of the paper's Figs. 2-5, (W/F [g_cat h/mol], conversion), read from a 400 dpi render of each figure
FIGURE_2 = {  # total methane conversion x_CH4
    848: [(0.129, 0.1050), (0.149, 0.1096), (0.200, 0.1233), (0.234, 0.1300), (0.281, 0.1374), (0.328, 0.1378)],
    823: [(0.129, 0.0567), (0.149, 0.0630), (0.150, 0.0641), (0.174, 0.0659), (0.187, 0.0702), (0.199, 0.0726),
          (0.231, 0.0750), (0.249, 0.0830), (0.289, 0.0813), (0.299, 0.0893), (0.347, 0.0861), (0.348, 0.0893),
          (0.365, 0.0904), (0.404, 0.0917)],
    798: [(0.132, 0.0281), (0.152, 0.0307), (0.204, 0.0363), (0.255, 0.0428), (0.355, 0.0472)],
    773: [(0.132, 0.0102), (0.152, 0.0109), (0.203, 0.0144), (0.254, 0.0169), (0.305, 0.0170), (0.355, 0.0200)],
}
FIGURE_3 = {  # conversion of methane into CO2, x_CO2
    848: [(0.129, 0.0873), (0.149, 0.0902), (0.199, 0.1022), (0.234, 0.1081), (0.281, 0.1126), (0.328, 0.1139)],
    823: [(0.129, 0.0489), (0.151, 0.0533), (0.151, 0.0557), (0.174, 0.0575), (0.187, 0.0613), (0.199, 0.0622),
          (0.232, 0.0655), (0.250, 0.0707), (0.289, 0.0708), (0.299, 0.0773), (0.347, 0.0744), (0.348, 0.0770),
          (0.365, 0.0788), (0.403, 0.0800)],
    798: [(0.133, 0.0250), (0.153, 0.0274), (0.204, 0.0326), (0.255, 0.0387), (0.356, 0.0430)],
    773: [(0.133, 0.0092), (0.154, 0.0104), (0.204, 0.0135), (0.255, 0.0156), (0.305, 0.0159), (0.356, 0.0184)],
}
FIGURE_4 = {  # total CO2 conversion x'_CO2
    673: [(0.117, 0.0798), (0.260, 0.1306), (0.418, 0.1644)],
    648: [(0.135, 0.0541), (0.301, 0.0925), (0.480, 0.1232)],
    623: [(0.126, 0.0296), (0.280, 0.0513), (0.447, 0.0714)],
    598: [(0.125, 0.0171), (0.276, 0.0303), (0.441, 0.0407)],
    573: [(0.135, 0.0092), (0.300, 0.0153), (0.480, 0.0215)],
}
FIGURE_5 = {  # conversion of CO2 into methane x'_CH4
    673: [(0.116, 0.0571), (0.260, 0.1060), (0.419, 0.1413)],
    648: [(0.134, 0.0387), (0.302, 0.0755), (0.481, 0.1066)],
    623: [(0.124, 0.0216), (0.281, 0.0421), (0.447, 0.0611)],
    598: [(0.123, 0.0112), (0.278, 0.0231), (0.441, 0.0336)],
    573: [(0.134, 0.0070), (0.301, 0.0121), (0.478, 0.0174)],
}


FIGURES = {  # run, species converted into (the key species itself for total conversion), points
    "Fig. 2": ("steam reforming", "CH4", FIGURE_2),
    "Fig. 3": ("steam reforming", "CO2", FIGURE_3),
    "Fig. 4": ("methanation", "CO2", FIGURE_4),
    "Fig. 5": ("methanation", "CH4", FIGURE_5),
}


def packed_bed(gas, T, run, space_times):
    """Molar flows over the key species' feed flow at each space time W/F [g_cat h/mol], isothermal at T and P."""
    feed, key, activity = RUNS[run]
    gas.TPX = T, P * 1e5, feed
    gas.set_multiplier(activity)
    bed = pt.FlowReactor(gas, clone=False)
    # Rates are per kg of catalyst, so with a 1 m^2 cross section each meter of bed holds 1 kg of catalyst
    bed.area = 1.0
    bed.energy_enabled = False
    F0 = 1e-6  # feed flow of the key species [kmol/s]
    mdot = F0 / gas.X[gas.species_index(key)] * gas.mean_molecular_weight
    bed.mass_flow_rate = mdot
    net = pt.ReactorNet([bed])
    flows = []
    for wf in space_times:
        if wf > 0.0:
            # catalyst mass [kg] = W/F [g_cat h/mol] * F0 [kmol/s] * 3600 s/h
            net.advance(wf * F0 * 3600.0)
        flows.append(mdot * gas.Y / gas.molecular_weights / F0)
    gas.set_multiplier(1.0)
    return np.array(flows)


def conversion(gas, T, figure, space_times):
    """The paper's conversion in `figure`: total conversion of the key species, or its conversion into another."""
    run, species, _ = FIGURES[figure]
    flow = packed_bed(gas, T, run, space_times)[:, gas.species_index(species)]
    return 1.0 - flow if species == RUNS[run][1] else flow


def plot(gas, filename):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(9, 7))
    colors = ["#d9480f", "#257de0", "#2b8a3e", "0.25", "#862e9c"]
    for ax, (figure, (run, species, points)) in zip(axes.flat, FIGURES.items()):
        key = RUNS[run][1]
        for color, (T, xy) in zip(colors, points.items()):
            ax.plot(SPACE_TIMES, conversion(gas, T, figure, SPACE_TIMES), color=color, lw=1.6, label=f"{T} K")
            ax.plot(*np.array(xy).T, ls="none", marker="o", ms=5, mfc="none", mec=color)
        title = f"total {key} conversion" if species == key else f"{key} converted into {species}"
        ax.set(xlim=(0, 0.5), ylim=(0, None), ylabel="conversion", title=f"{figure}: {title}",
               xlabel=f"W/F [g catalyst h/mol {key}]")
        ax.legend(frameon=False, fontsize=8, loc="upper left")
        ax.grid(color="0.9")
    fig.suptitle("Xu and Froment (1989) rate equations in Cantera (lines) and the paper's measurements (circles), 10 bar",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(plot_file=None):
    gas = pt.Solution(MECHANISM)
    print(f"{MECHANISM}: {gas.n_species} species, {gas.n_reactions} reactions")
    ratios = {}
    for figure, (_, _, points) in FIGURES.items():
        ratios[figure] = {T: conversion(gas, T, figure, np.array(xy)[:, 0]) / np.array(xy)[:, 1]
                          for T, xy in points.items()}
        row = ", ".join(f"{T} K: {np.mean(r):.2f}" for T, r in ratios[figure].items())
        print(f"{figure}, mean of model over measured: {row}")
    if plot_file:
        plot(gas, plot_file)
    return ratios


if __name__ == "__main__":
    main(plot_file="steam_reforming_mechanism.png")
