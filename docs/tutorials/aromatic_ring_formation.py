"""
Routes to the first aromatic ring in the sooting C2H2/O2/Ar flame of Bastin et al. (1989), after
Miller and Melius (1992), Figs. 5 and 6, with USC Mech II and carbon flux graphs.
"""

import hashlib
import re
import urllib.request
from pathlib import Path

import cantera as ct
import numpy as np

import pantera as pt

# USC Mech II (Wang et al. 2007), from Wayback Machine snapshots of the Wang lab page at ignis.usc.edu
ARCHIVE = {
    "USC_Mech_ver_II.txt": "https://web.archive.org/web/20170201191216id_/http://ignis.usc.edu/Mechanisms/USC-Mech%20II/USC_Mech_ver_II.txt",
    "thermdat.txt": "https://web.archive.org/web/20170202000354id_/http://ignis.usc.edu/Mechanisms/USC-Mech%20II/thermdat.txt",
    "trandat.txt": "https://web.archive.org/web/20170202004417id_/http://ignis.usc.edu/Mechanisms/USC-Mech%20II/trandat.txt",
}
FILES = {"mech": "USC_Mech_ver_II.txt", "thermo": "thermdat.txt", "transport": "trandat.txt"}
# SHA-256 of the files as downloaded on 2026-12-22
SHA256 = {
    "USC_Mech_ver_II.txt": "1f999b6523cb4a7f5790582ce6d85901a70f6b7e2bfa68a32b7becf1340d6f1c",
    "thermdat.txt": "2fbed6c4c5362dc8e9f46a04c9325a3db0c992de9754e777c32626a5df45afed",
    "trandat.txt": "35c110cd2275845c4f4e4d57325cb59e4065ac7403b641cbd1cb7a3e1f6ca783",
}
# The flame of Bastin et al.: fresh gas, pressure [Pa], unburnt gas velocity [m/s] and temperature [K]
FRESH = "C2H2:0.275, O2:0.275, AR:0.45"
P = 2.6e3
U_UNBURNT, T_UNBURNT = 0.97, 300.0
WIDTH = 0.03
# Temperature profile II (thermocouple 5e-4 m from the sampling cone) of Bastin et al., Fig. 2a,
# (z [cm], T [K]), read from a 600 dpi render of the figure
PROFILE_II = [
    (0.075, 488), (0.129, 533), (0.185, 612), (0.238, 704), (0.285, 771), (0.338, 856), (0.392, 991),
    (0.438, 1113), (0.508, 1232), (0.540, 1304), (0.604, 1444), (0.704, 1699), (0.804, 1801), (1.008, 1860),
    (1.200, 1848), (1.508, 1810), (2.0, 1801), (3.0, 1777),
]
# Measurements of Bastin et al. as plotted in Miller and Melius, (z [cm], mole fraction),
# read from 300 dpi renders of Figs. 5 and 6
FIGURE_6_C6H6 = [
    (0.105, 5.2e-07), (0.155, 1.4e-06), (0.201, 2.1e-06), (0.259, 3.1e-06), (0.31, 5.4e-06), (0.352, 9.2e-06),
    (0.403, 1.4e-05), (0.445, 2.5e-05), (0.499, 4e-05), (0.542, 5.6e-05), (0.592, 5.9e-05), (0.643, 5.4e-05),
    (0.697, 4.2e-05), (0.751, 3.4e-05), (0.798, 2.8e-05), (0.84, 2.4e-05), (0.89, 2.2e-05), (0.941, 2e-05),
    (0.995, 1.8e-05), (1.053, 1.7e-05), (1.146, 1.5e-05), (1.239, 1.3e-05), (1.336, 1.2e-05), (1.432, 1.1e-05),
    (1.521, 1e-05), (1.607, 9.8e-06), (1.696, 9.2e-06), (1.773, 8.7e-06), (1.858, 8.4e-06), (1.943, 8e-06),
    (2.033, 7.8e-06), (2.207, 7.1e-06), (2.393, 7e-06), (2.598, 6.6e-06), (2.795, 6.3e-06), (3.0, 5.4e-06),
]
FIGURE_5_C4H3 = [
    (0.194, 0.0), (0.248, 3.1e-07), (0.298, 8.4e-07), (0.348, 1.5e-06), (0.399, 3.1e-06), (0.445, 6.2e-06),
    (0.496, 1e-05), (0.546, 1.6e-05), (0.639, 2.9e-05), (0.693, 3e-05), (0.739, 3.1e-05), (0.79, 3.1e-05),
    (0.836, 2.9e-05), (0.887, 2.7e-05), (0.937, 2.5e-05), (0.987, 2.2e-05), (1.038, 1.8e-05), (1.138, 1.4e-05),
    (1.239, 1.2e-05), (1.336, 1.2e-05), (1.432, 1.2e-05), (1.537, 1.2e-05), (1.634, 1.1e-05), (1.731, 1.1e-05),
    (1.827, 1.1e-05), (1.932, 1.1e-05), (2.029, 1e-05), (2.187, 9.9e-06), (2.393, 9.6e-06), (2.594, 8.9e-06),
    (2.791, 8.2e-06), (2.989, 7.6e-06),
]
FIGURE_5_C4H5 = [
    (0.097, 1.7e-07), (0.151, 2.8e-07), (0.201, 3.9e-07), (0.248, 6.5e-07), (0.298, 9.4e-07), (0.345, 1.4e-06),
    (0.395, 2.1e-06), (0.437, 2.7e-06), (0.488, 3.6e-06), (0.534, 4.1e-06), (0.581, 4.4e-06), (0.639, 4.3e-06),
    (0.689, 3.6e-06), (0.739, 2.9e-06), (0.786, 2e-06), (0.844, 1.6e-06), (0.887, 1.3e-06), (0.941, 1.2e-06),
    (0.987, 1.1e-06), (1.041, 1e-06), (1.142, 1e-06), (1.235, 9.7e-07), (1.332, 9.3e-07), (1.429, 9.2e-07),
    (1.533, 9e-07), (1.634, 8.8e-07), (1.734, 8.4e-07), (1.827, 8.3e-07), (1.928, 8e-07), (2.025, 7.8e-07),
    (2.187, 7.1e-07), (2.393, 6.7e-07), (2.594, 6.8e-07), (2.791, 7.1e-07), (2.981, 7.3e-07),
]
# The C3, C4, and C6 species whose strongest carbon routes from acetylene the route graph draws
ROUTE_TARGETS = ["C3H3", "nC4H3", "iC4H3", "nC4H5", "iC4H5", "C6H5", "C6H6"]


def download(work_dir):
    """Download the three files once and check their checksums."""
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    for name, url in ARCHIVE.items():
        if not (work_dir / name).exists():
            request = urllib.request.Request(url, headers={"User-Agent": "pantera-tutorial"})
            (work_dir / name).write_bytes(urllib.request.urlopen(request).read())
        digest = hashlib.sha256((work_dir / name).read_bytes()).hexdigest()
        assert digest == SHA256[name], f"{name} differs from the version this tutorial was written for"
    return work_dir


def patch(work_dir):
    """Write copies of the files that Cantera's ck2yaml reads to work_dir/patched."""
    work_dir = Path(work_dir)
    patched = work_dir / "patched"
    patched.mkdir(exist_ok=True)
    read = lambda key: (work_dir / FILES[key]).read_text(encoding="utf-8-sig")
    mech = read("mech")
    # Notes follow the last END of the reactions
    mech = mech[:[m.start() for m in re.finditer(r"(?m)^END\s*$", mech)][-1]] + "END\n"
    # One falloff line separates its TROE parameters with commas
    mech = mech.replace("TROE/ 0.902, 696., 358., 3856.     /", "TROE/ 0.902 696. 358. 3856. /")
    (patched / FILES["mech"]).write_text(mech)
    # The thermodynamic file starts with a byte-order mark (dropped by utf-8-sig) and ends with ENDOFDATA
    (patched / FILES["thermo"]).write_text(read("thermo").replace("ENDOFDATA", "END"))
    # A block of binary diffusion fits follows the END of the species transport data
    transport = read("transport")
    (patched / FILES["transport"]).write_text(transport[:re.search(r"(?m)^END\s*$", transport).start()])
    return patched


def convert(work_dir):
    """Convert the patched files to Cantera YAML; permissive keeps the first of repeated transport entries."""
    patched = patch(work_dir)
    return pt.import_chemkin(patched / FILES["mech"], thermo=patched / FILES["thermo"],
                             transport=patched / FILES["transport"], name="usc_mech_ii",
                             directory=work_dir, permissive=True)


def flame(gas):
    """Burner-stabilized flame of Bastin et al. with profile II imposed and the energy equation off."""
    gas.TPX = T_UNBURNT, P, FRESH
    f = ct.BurnerFlame(gas, width=WIDTH)
    f.burner.mdot = gas.density * U_UNBURNT
    z, T = np.array(PROFILE_II).T
    # Below the first measured point the profile holds its first value
    pos, T = np.r_[0.0, z / 100.0 / WIDTH], np.r_[T[0], T]
    f.set_initial_guess()
    f.energy_enabled = False
    f.flame.set_profile("T", pos, T)
    f.flame.set_fixed_temp_profile(pos, T)
    f.transport_model = "mixture-averaged"
    f.set_refine_criteria(ratio=3, slope=0.1, curve=0.2)
    f.solve(loglevel=0, refine_grid=True)
    return f


def grid_states(gas, f):
    """The gas state at each grid point, and the grid spacing each state stands for."""
    states = []
    for j in range(len(f.grid)):
        gas.TPY = f.T[j], f.P, f.Y[:, j]
        states.append(gas.state.copy())
    return states, np.gradient(f.grid)


def ring_formation(gas, f):
    """{equation: first-ring formation [kmol/m^2/s]} over the flame, for each reaction that joins species
    of five or fewer carbon atoms into C6H6 or C6H5; negative when the reaction runs toward the smaller species."""
    rings = {"C6H6", "C6H5"}
    small = lambda side: all(gas.n_atoms(s, "C") < 6 for s in side)
    picks = {}
    for i, r in enumerate(gas.reactions()):
        if rings & set(r.products) and small(r.reactants):
            picks[i] = 1.0
        elif rings & set(r.reactants) and small(r.products):
            picks[i] = -1.0
    total = dict.fromkeys(picks, 0.0)
    for state, dz in zip(*grid_states(gas, f)):
        gas.state = state
        q = gas.net_rates_of_progress
        for i, sign in picks.items():
            total[i] += sign * q[i] * dz
    return {gas.reaction(i).equation: v for i, v in sorted(total.items(), key=lambda e: -abs(e[1]))}


def carbon_routes(gas, f):
    """Carbon flux integrated over the flame, in percent of the carbon entering, restricted to the strongest
    routes from C2H2 to ROUTE_TARGETS; and those routes."""
    states, spans = grid_states(gas, f)
    graph = pt.graphs.integrated_flux_graph(gas, states, "C", spans)
    gas.TPX = T_UNBURNT, P, FRESH
    carbon_in = f.burner.mdot * gas.elemental_mass_fraction("C") / gas.atomic_weight("C")
    share = pt.graphs.branching(graph)
    routes = {t: pt.graphs.strongest_path(share, "C2H2", t) for t in ROUTE_TARGETS}
    names = list(dict.fromkeys(s for route in routes.values() for s in route))
    sub = graph.subgraph(names)
    return pt.graphs.Graph(sub.names, 100.0 * sub.weights / carbon_in), routes


def plot(gas, f, filename):
    import matplotlib.pyplot as plt

    z = 100.0 * f.grid
    X = lambda *names: sum(f.X[gas.species_index(s)] for s in names)
    panels = [
        ("Temperature [K]", f.T, PROFILE_II, 1.0),
        ("C6H6 mole fraction x 1e4", X("C6H6"), FIGURE_6_C6H6, 1e4),
        ("C4H3 mole fraction x 1e4 (n + i)", X("nC4H3", "iC4H3"), FIGURE_5_C4H3, 1e4),
        ("C4H5 mole fraction x 1e5 (n + i)", X("nC4H5", "iC4H5"), FIGURE_5_C4H5, 1e5),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), sharex=True)
    for ax, (label, model, data, scale) in zip(axes.flat, panels):
        data = np.array(data)
        ax.plot(z, scale * model, color="#257de0", lw=1.8, label="USC Mech II")
        ax.plot(data[:, 0], scale * data[:, 1], ls="none", marker="o", ms=4, mfc="none", mec="0.25",
                label="Bastin et al.")
        ax.set(ylabel=label, xlim=(0, 3))
        ax.grid(color="0.9")
    axes[0, 0].legend(frameon=False, loc="lower right")
    for ax in axes[1]:
        ax.set_xlabel("Distance from the burner [cm]")
    fig.suptitle("C2H2/O2/Ar, equivalence ratio 2.5, 2.6 kPa")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(work_dir="usc_mech_ii", plot_file=None, dot_file=None):
    path = convert(download(work_dir))
    pt.suppress_thermo_warnings()
    gas = pt.Solution(str(path))
    print(f"USC Mech II: {gas.n_species} species, {gas.n_reactions} reactions")

    f = flame(gas)
    k = gas.species_index("C6H6")
    print(f"Flame: {len(f.grid)} grid points; C6H6 {f.X[k, -1]:.3g} at {100 * f.grid[-1]:.1f} cm")

    rings = ring_formation(gas, f)
    formed = sum(v for v in rings.values() if v > 0)
    print("First-ring formation, percent of the total formed:")
    for eq, v in rings.items():
        if abs(v) > 1e-3 * formed:
            print(f"  {eq}: {100 * v / formed:.2f}")

    graph, routes = carbon_routes(gas, f)
    for target, route in routes.items():
        print(f"Strongest route to {target}: {' -> '.join(route)}")
    if dot_file:
        Path(dot_file).write_text(graph.to_dot(threshold=0.01, digits=3, max_width=6) + "\n")
    if plot_file:
        plot(gas, f, plot_file)
    return f, rings, graph, routes


if __name__ == "__main__":
    main(plot_file="aromatic_ring_formation.png", dot_file="aromatic-ring-routes.dot")
