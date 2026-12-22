"""
Directed Relation Graph with Error Propagation (DRGEP), after Pepiot-Desjardins and
Pitsch (2008), Fig. 4: the error in iso-octane from removing each species of the
LLNL iso-octane mechanism, against the species' DRGEP coefficient, with and
without error propagation.
"""

import hashlib
import os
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
# The paper's Fig. 4 case: isochoric, adiabatic, stoichiometric iso-octane-air
T0, P0, PHI = 1000.0, 13.0e5, 1.0
# End of every ignition run [s], about three times the ignition delay
T_END = 0.01
# Progress variable of the paper: Y_CO + Y_CO2 + Y_H2O
PROGRESS = ["co", "co2", "h2o"]
# Every this many integrator steps, the detailed run saves a state for the coefficients
SAMPLE_EVERY = 10


def download(work_dir):
    """Download the mechanism and thermo files into work_dir, once, and check their checksums."""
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
    """
    Convert to Cantera YAML. Ignition needs no transport data, so the transport file is
    left out. The thermo file lists ch3chcoch3 twice; ck2yaml keeps the first entry, as
    Chemkin does. Some third-body reactions repeat an explicit-collider reaction, which
    the YAML marks as duplicates.
    """
    work_dir = Path(work_dir)
    path = pt.import_chemkin(work_dir / FILES["mech"], thermo=work_dir / FILES["thermo"],
                             name="llnl_ic8_v2", directory=work_dir, permissive=True)
    text = path.read_text()
    assert text.count("  kinetics: gas\n") == 1
    path.write_text(text.replace("  kinetics: gas\n",
                                 "  kinetics: gas\n  explicit-third-body-duplicates: mark-duplicate\n"))
    return path


def ignite(gas, sample_every=None):
    """
    Isochoric, adiabatic ignition from T0, P0 to T_END. Returns the times, the fuel mass
    fraction, the progress variable, and, with ``sample_every``, saved gas states.
    """
    gas.TP = T0, P0
    gas.set_equivalence_ratio(PHI, FUEL, "o2:1, n2:3.76")
    reactor = pt.IdealGasReactor(gas, clone=False)
    net = pt.ReactorNet([reactor])
    k_fuel = gas.species_index(FUEL)
    k_prog = [gas.species_index(s) for s in PROGRESS]
    t, fuel, progress, states = [0.0], [gas.Y[k_fuel]], [gas.Y[k_prog].sum()], []
    while net.time < T_END:
        net.step()
        t.append(net.time)
        fuel.append(gas.Y[k_fuel])
        progress.append(gas.Y[k_prog].sum())
        if sample_every and len(t) % sample_every == 0:
            states.append(gas.state.copy())
    return np.array(t), np.array(fuel), np.array(progress), states


def fuel_error(reference, run):
    """
    Integrated error in the fuel profile against the progress variable, each run's progress
    scaled by its own final value, relative to the integral of the detailed fuel profile.
    A run that does not reach half the detailed final progress counts as error 1.
    """
    (_, f0, c0, _), (_, f1, c1, _) = reference, run
    if c1[-1] < 0.5 * c0[-1]:
        return 1.0
    grid = np.linspace(0.0, 1.0, 401)
    profile = [np.interp(grid, np.maximum.accumulate(c / c[-1]), f) for f, c in ((f0, c0), (f1, c1))]
    return min(1.0, np.trapezoid(np.abs(profile[1] - profile[0]), grid) / np.trapezoid(profile[0], grid))


def scaling(gas, states):
    """
    The paper's Eqs. (16)-(19): at each state, the fuel's share of each element's net
    exchange, scaled by that share's largest value over the run, maximized over elements.
    """
    counts = np.array([[gas.n_atoms(s, e) for e in gas.element_names] for s in gas.species_names])
    k = gas.species_index(FUEL)
    shares = []
    for state in states:
        gas.state = state
        net = gas.net_production_rates
        exchange = counts.T @ np.maximum(net, 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            shares.append(np.where(exchange > 0, counts[k] * abs(net[k]) / exchange, 0.0))
    shares = np.array(shares)
    peak = shares.max(axis=0)
    return (shares[:, peak > 0] / peak[peak > 0]).max(axis=1)


def coefficients(gas, states):
    """
    R of each species for the fuel, the paper's Eq. (20) with one target: the largest
    scaled path coefficient over the sampled states, with error propagation (strongest
    path, Eqs. 14-15) and without (weakest link, Eqs. 12-13), both on Eq. (4) graphs.
    """
    alpha = scaling(gas, states)
    with_ep, without_ep = np.zeros(gas.n_species), np.zeros(gas.n_species)
    for a, state in zip(alpha, states):
        gas.state = state
        graph = pt.graphs.drgep_graph(gas)
        with_ep = np.maximum(with_ep, a * np.array(list(pt.graphs.strongest_paths(graph, [FUEL]).values())))
        without_ep = np.maximum(without_ep, a * np.array(list(pt.graphs.widest_paths(graph, [FUEL]).values())))
    return dict(zip(gas.species_names, with_ep)), dict(zip(gas.species_names, without_ep))


_gas, _reference = None, None


def _start_worker(path, reference):
    global _gas, _reference
    pt.suppress_thermo_warnings()
    _gas, _reference = pt.Solution(str(path)), reference


def removal_error(species):
    """Fuel error from removing ``species``: every reaction it takes part in gets a rate multiplier of zero."""
    k = _gas.species_index(species)
    involved = np.flatnonzero(_gas.reactant_stoich_coeffs[k] + _gas.product_stoich_coeffs[k])
    for i in involved:
        _gas.set_multiplier(0.0, i)
    try:
        return fuel_error(_reference, ignite(_gas))
    finally:
        for i in involved:
            _gas.set_multiplier(1.0, i)


def removal_errors(path, reference, species, processes=None):
    """removal_error() for each species, in parallel worker processes, or in this process with processes=1."""
    if processes == 1:
        _start_worker(path, reference)
        return {s: removal_error(s) for s in species}
    with Pool(processes, initializer=_start_worker, initargs=(path, reference)) as pool:
        return dict(zip(species, pool.map(removal_error, species, chunksize=4)))


def plot(R_with, R_without, errors, filename):
    import matplotlib.pyplot as plt

    names = list(errors)
    e = np.maximum([errors[n] for n in names], 1e-10)
    fig, ax = plt.subplots(figsize=(5.5, 5.2))
    ax.plot([R_without[n] for n in names], e, ls="none", marker="o", ms=3.5, mfc="none",
            mec="0.35", label="No Error Propagation")
    ax.plot([R_with[n] for n in names], e, ls="none", marker="o", ms=3.5, color="#257de0",
            label="Using Error Propagation")
    ax.plot([1e-10, 1], [1e-10, 1], color="0.15", lw=1, label="Optimal case")
    ax.set(xscale="log", yscale="log", xlim=(1e-10, 1.5), ylim=(1e-10, 1.5),
           xlabel="R (iso-octane, species S)", ylabel="Error on iso-octane",
           title="Isochoric ignition, iso-octane-air, 13 bar, 1000 K")
    ax.legend(frameon=False, loc="upper left")
    ax.grid(color="0.9")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(work_dir="llnl_ic8", species=None, processes=None, plot_file=None):
    path = convert(download(work_dir))
    pt.suppress_thermo_warnings()
    gas = pt.Solution(str(path))
    print(f"LLNL iso-octane: {gas.n_species} species, {gas.n_reactions} reactions")

    reference = ignite(gas, sample_every=SAMPLE_EVERY)
    t, fuel, progress, states = reference
    print(f"Detailed run: {len(t)} steps, {len(states)} sampled states, "
          f"ignition at {t[np.argmax(np.gradient(progress, t))] * 1e3:.2f} ms")

    R_with, R_without = coefficients(gas, states)
    candidates = species or [s for s in gas.species_names if s != FUEL]
    errors = removal_errors(path, reference[:3] + ([],), candidates, processes)

    def summary(R, label):
        x, y = np.log10([max(R[s], 1e-12) for s in candidates]), np.log10([max(errors[s], 1e-12) for s in candidates])
        print(f"{label}: correlation of log error with log R {np.corrcoef(x, y)[0, 1]:.2f}")

    summary(R_with, "With error propagation")
    summary(R_without, "Without error propagation")
    if plot_file:
        plot(R_with, R_without, errors, plot_file)
    return R_with, R_without, errors


if __name__ == "__main__":
    main(plot_file="drgep_iso_octane.png")
