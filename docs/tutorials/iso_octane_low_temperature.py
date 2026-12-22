"""
Low- and high-temperature oxidation of iso-octane as carbon flux graphs, after Curran et al. (2002),
Figs. 2 and 14, on the Lawrence Livermore National Laboratory (LLNL) iso-octane mechanism.
"""

import hashlib
import urllib.request
from multiprocessing import Pool
from pathlib import Path

import numpy as np

import pantera as pt

# LLNL iso-octane mechanism, Version 2 (Curran et al. 2002), Chemkin files
URL = "https://combustion.llnl.gov/sites/combustion/files/"
FILES = {"mech": "ic8_2e_mech.txt", "thermo": "ic8_2c_therm.txt"}
# SHA-256 of the files as downloaded on 2026-12-21
SHA256 = {
    "ic8_2e_mech.txt": "5a95dd6425f4c95827ed47658e5069853a75cda8246c32a592de97a3be019731",
    "ic8_2c_therm.txt": "2d3c56435a9c6986713ba5889dc84d322842f2a58b466b15ff8148623f833e59",
}
FUEL = "ic8h18"
# The paper's Fig. 14: iso-octane-air in a shock tube at 40 bar
P0 = 40.0e5
PHIS = (0.5, 1.0, 2.0)
# Initial temperatures of the ignition sweep, as 1000/T [1/K]
INVERSE_T = np.linspace(0.80, 1.45, 14)
# Points of the paper's Fig. 14 (Fieweger et al.), (1000/T [1/K], ignition delay [ms]),
# read from a 400 dpi render of the figure
FIGURE_14_DATA = {
    0.5: [(0.857, 0.14), (0.948, 0.73), (1.022, 1.9), (1.036, 2.1), (1.092, 4.9), (1.115, 6.8)],
    1.0: [(0.840, 0.073), (0.923, 0.34), (0.956, 0.51), (1.008, 0.82), (1.053, 1.3), (1.097, 1.8),
          (1.141, 2.8), (1.144, 3.2), (1.189, 4.2), (1.256, 4.5), (1.302, 5.1), (1.351, 6.0),
          (1.387, 7.8), (1.398, 7.5), (1.433, 10.0)],
    2.0: [(0.806, 0.030), (0.850, 0.067), (0.906, 0.17), (0.957, 0.40), (1.041, 1.1), (1.136, 3.6),
          (1.167, 3.9), (1.241, 3.0), (1.304, 2.8), (1.378, 3.4)],
}
# Low- and high-temperature cases for the flux graphs, stoichiometric
FLUX_T = (700.0, 1100.0)
# The flux graphs cover the time until this fraction of the fuel is consumed
FUEL_FRACTION = 0.2
# The flux run saves a state each time another 1/N_SAMPLES of FUEL_FRACTION is consumed
N_SAMPLES = 40
# End of every ignition run [s]
T_END = 0.2


def download(work_dir):
    """Download the mechanism and thermo files once and check their checksums."""
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    for name in FILES.values():
        if not (work_dir / name).exists():
            # The LLNL server refuses Python's default User-Agent
            request = urllib.request.Request(URL + name, headers={"User-Agent": "pantera-tutorial"})
            (work_dir / name).write_bytes(urllib.request.urlopen(request).read())
        digest = hashlib.sha256((work_dir / name).read_bytes()).hexdigest()
        assert digest == SHA256[name], f"{name} differs from the version this tutorial was written for"
    return work_dir


def convert(work_dir):
    """Convert to Cantera YAML, without transport data, marking third-body duplicates."""
    work_dir = Path(work_dir)
    path = pt.import_chemkin(work_dir / FILES["mech"], thermo=work_dir / FILES["thermo"],
                             name="llnl_ic8_v2", directory=work_dir, permissive=True)
    text = path.read_text()
    if "explicit-third-body-duplicates" not in text:
        assert text.count("  kinetics: gas\n") == 1
        path.write_text(text.replace("  kinetics: gas\n",
                                     "  kinetics: gas\n  explicit-third-body-duplicates: mark-duplicate\n"))
    return path


def reactor(gas, T0, phi):
    """Constant-volume adiabatic reactor of iso-octane-air at T0 and P0."""
    gas.TP = T0, P0
    gas.set_equivalence_ratio(phi, FUEL, "o2:1, n2:3.76")
    r = pt.IdealGasReactor(gas, clone=False)
    return r, pt.ReactorNet([r])


def ignition_delay(gas, T0, phi):
    """Time of the largest temperature rise rate [s], or None without ignition by T_END."""
    r, net = reactor(gas, T0, phi)
    t, T = [0.0], [T0]
    while net.time < T_END and r.T < T0 + 1500.0:
        net.step()
        t.append(net.time)
        T.append(r.T)
    if r.T < T0 + 400.0:
        return None
    return t[int(np.argmax(np.gradient(T, t)))]


def _start_worker(path):
    global _gas
    pt.suppress_thermo_warnings()
    _gas = pt.Solution(str(path))


def _delay(case):
    T0, phi = case
    return ignition_delay(_gas, T0, phi)


def ignition_delays(path, processes=None):
    """{phi: ignition delays [s]} over the 1000/T of INVERSE_T, one worker process per core."""
    cases = [(1000.0 / x, phi) for phi in PHIS for x in INVERSE_T]
    with Pool(processes, initializer=_start_worker, initargs=(path,)) as pool:
        taus = pool.map(_delay, cases)
    n = len(INVERSE_T)
    return {phi: taus[i * n:(i + 1) * n] for i, phi in enumerate(PHIS)}


def early_states(gas, T0, phi=1.0):
    """States and their time spans until FUEL_FRACTION of the fuel is consumed, N_SAMPLES + 1 states."""
    r, net = reactor(gas, T0, phi)
    k = gas.species_index(FUEL)
    y0 = gas.Y[k]
    states, times = [gas.state.copy()], [0.0]
    for target in np.linspace(1.0, 1.0 - FUEL_FRACTION, N_SAMPLES + 1)[1:]:
        while gas.Y[k] > target * y0:
            net.step()
        states.append(gas.state.copy())
        times.append(net.time)
    return states, np.gradient(times), net.time


def figure_2_groups(gas):
    """The species classes of the paper's Fig. 2, by LLNL species name, plus the remaining C8 species."""
    names = gas.species_names
    groups = {
        "iC8H18": [FUEL],
        "xC8H17": [s for s in names if s[1:] == "c8h17"],
        "xC8H17O2": [s for s in names if s[1:] == "c8h17o2"],
        "xC8H16OOH-y": [s for s in names if "c8h16ooh-" in s and not s.endswith("o2")],
        "xC8H16OOH-yO2": [s for s in names if "c8h16ooh-" in s and s.endswith("o2")],
        "iC8ket": [s for s in names if s.startswith("ic8ket")],
        "iC8H16": ["ic8h16", "jc8h16"],
        "cyclic ethers": [s for s in names if s.startswith("ic8eter")],
        "xC8H17O2H and xC8H17O": [s for s in names if s[1:] in ("c8h17o2h", "c8h17o")],
        "C7 and smaller": [s for s in names if 0 < gas.n_atoms(s, "C") < 8],
    }
    grouped = {s for species in groups.values() for s in species}
    groups["other C8"] = [s for s in names if gas.n_atoms(s, "C") == 8 and s not in grouped]
    return groups


def carbon_flux(gas, T0):
    """Carbon flux over the early states, lumped onto the Fig. 2 classes, in percent of the fuel's carbon."""
    states, spans, _ = early_states(gas, T0)
    graph = pt.graphs.integrated_flux_graph(gas, states, "C", spans)
    lumped = pt.graphs.lump(graph, figure_2_groups(gas))
    fuel_out = lumped.weights[lumped.index("iC8H18")].sum()
    return pt.graphs.Graph(lumped.names, 100.0 * lumped.weights / fuel_out)


def plot(delays, filename):
    import matplotlib.pyplot as plt

    colors = {0.5: "#d9480f", 1.0: "#257de0", 2.0: "0.25"}
    markers = {0.5: "o", 1.0: "s", 2.0: "^"}
    fig, ax = plt.subplots(figsize=(6, 4.8))
    for phi in PHIS:
        x = [a for a, tau in zip(INVERSE_T, delays[phi]) if tau]
        y = [1e3 * tau for tau in delays[phi] if tau]
        ax.plot(x, y, color=colors[phi], lw=1.8, label=f"Model, $\\phi$ = {phi}")
        data = np.array(FIGURE_14_DATA[phi])
        ax.plot(data[:, 0], data[:, 1], ls="none", marker=markers[phi], ms=6, mfc="none",
                mec=colors[phi], label=f"Fieweger et al., $\\phi$ = {phi}")
    ax.axvspan(1000 / 910, 1000 / 770, color="0.93", zorder=0)
    ax.set(yscale="log", xlim=(0.78, 1.47), ylim=(0.01, 100), xlabel="1000/T [1/K]",
           ylabel="Ignition delay [ms]", title="Iso-octane-air, 40 bar")
    ax.legend(frameon=False, fontsize=8, loc="upper left", ncol=2)
    ax.grid(color="0.9")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(work_dir="llnl_ic8", processes=None, plot_file=None, dot_dir=None):
    path = convert(download(work_dir))
    pt.suppress_thermo_warnings()
    gas = pt.Solution(str(path))
    print(f"LLNL iso-octane: {gas.n_species} species, {gas.n_reactions} reactions")

    delays = ignition_delays(path, processes)
    for phi in PHIS:
        row = ", ".join(f"{1000 / x:.0f} K: {1e3 * tau:.3g} ms" if tau else f"{1000 / x:.0f} K: none"
                        for x, tau in zip(INVERSE_T, delays[phi]))
        print(f"phi = {phi}: {row}")

    graphs = {}
    for T0 in FLUX_T:
        graphs[T0] = carbon_flux(gas, T0)
        print(f"Carbon flux at {T0:.0f} K, percent of fuel carbon:")
        for a, b, w in sorted(graphs[T0].edges(1.0), key=lambda e: -e[2]):
            print(f"  {a} -> {b}: {w:.1f}")
        if dot_dir:
            dot = graphs[T0].to_dot(threshold=1.0, digits=3, max_width=6)
            (Path(dot_dir) / f"iso-octane-flux-{T0:.0f}K.dot").write_text(dot + "\n")
    if plot_file:
        plot(delays, plot_file)
    return delays, graphs


if __name__ == "__main__":
    main(plot_file="iso_octane_low_temperature.png", dot_dir=".")
