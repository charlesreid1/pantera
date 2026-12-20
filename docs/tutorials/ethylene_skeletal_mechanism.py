"""
Skeletal mechanism by directed relation graph (Lu and Law 2005): download the
70-species Qin et al. (2000) mechanism, patch the published files so Cantera
can read them, reduce the mechanism for ethylene-air autoignition, and compare
ignition delays of the detailed and skeletal mechanisms.
"""

import hashlib
import urllib.request
from pathlib import Path

import numpy as np

import pantera as pt

# Chemkin files of Qin et al. (2000), published by the Wang lab at
# https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/
# and downloaded here from Wayback Machine snapshots of 2026-12-20
ARCHIVE = {
    "Mech.txt": "https://web.archive.org/web/20261220233725id_/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/Mech.txt",
    "thermo.txt": "https://web.archive.org/web/20261220233732id_/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/thermo.txt",
    "trandat.txt": "https://web.archive.org/web/20261220233821id_/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/trandat.txt",
}
FILES = {"mech": "Mech.txt", "thermo": "thermo.txt", "transport": "trandat.txt"}
# SHA-256 of the files as downloaded on 2026-12-20 (server Last-Modified 2013-10-23)
SHA256 = {
    "Mech.txt": "cf77e5338094c4b2288d16e75f8f4bac322bad698b108a4a0a229fe9a208cbb0",
    "thermo.txt": "216e730a98dc1804ffcff1d2335464946e9c78507a1a5d7c40f1cd73938bfacb",
    "trandat.txt": "753370e761ddb566d48613652473b80aac15500e9a25da89798ab96815b28322",
}
# Reduction conditions of the paper: autoignition at these pressures, ratios, temperatures
REDUCE_P_ATM = [0.1, 1.0, 30.0]
REDUCE_PHI = [0.7, 1.0, 1.3]
REDUCE_T = [1000.0, 1200.0, 1400.0, 1600.0, 1800.0]
# Starting set: the fuel plus the inert species
START = ["C2H4", "N2", "AR"]
# Threshold for the skeletal mechanism, the paper's value
EPS = 0.16


def download(work_dir):
    """Download the three Chemkin files into work_dir/original, once, and check their checksums."""
    original = Path(work_dir) / "original"
    original.mkdir(parents=True, exist_ok=True)
    for name in FILES.values():
        if not (original / name).exists():
            urllib.request.urlretrieve(ARCHIVE[name], original / name)
        digest = hashlib.sha256((original / name).read_bytes()).hexdigest()
        assert digest == SHA256[name], (
            f"{name} differs from the version the patches were written for"
        )
    return original


def replace(text, old, new, count=1):
    """Replace old with new, and fail loudly if the published file has changed."""
    assert text.count(old) == count, (
        f"expected {count} of {old!r} in the published file"
    )
    return text.replace(old, new)


def patch(original, work_dir):
    """Write patched copies of the Chemkin files to work_dir/patched."""
    patched = Path(work_dir) / "patched"
    patched.mkdir(parents=True, exist_ok=True)

    (patched / FILES["mech"]).write_bytes((original / FILES["mech"]).read_bytes())

    thermo = (original / FILES["thermo"]).read_bytes()
    # The file starts with a UTF-8 byte-order mark, which hides the THERMO keyword
    thermo = replace(thermo, b"\xef\xbb\xbfTHERMO", b"THERMO")
    # The section ends with ENDOFDATA, which Cantera's ck2yaml does not recognize
    thermo = replace(thermo, b"ENDOFDATA", b"END")
    # CH2CHO's fourth low-temperature coefficient lost its minus sign (GRI 3.0 has
    # -7.15858310E-09); the unused copy of the entry under the name C2H3O has the same typo
    thermo = replace(
        thermo,
        b" 0.71585831E-08 0.28673851E-11",
        b"-0.71585831E-08 0.28673851E-11",
        count=2,
    )
    (patched / FILES["thermo"]).write_bytes(thermo)

    # Transport data lists C4H6 three times (with two different diameters), and C4H, C4H2, C4H2OH twice
    lines, seen = [], set()
    for line in (original / FILES["transport"]).read_bytes().split(b"\n"):
        fields = line.split()
        if len(fields) >= 7 and fields[1] in (b"0", b"1", b"2"):
            if fields[0] in seen:
                continue
            seen.add(fields[0])
        lines.append(line)
    (patched / FILES["transport"]).write_bytes(b"\n".join(lines))
    return patched


def convert(patched, work_dir):
    """Convert the patched files to Cantera YAML with pt.import_chemkin()."""
    return pt.import_chemkin(
        patched / FILES["mech"],
        thermo=patched / FILES["thermo"],
        transport=patched / FILES["transport"],
        name="qin2000",
        directory=work_dir,
    )


def set_mixture(gas, T, P_atm, phi):
    gas.TP = T, P_atm * pt.one_atm
    gas.set_equivalence_ratio(phi, "C2H4", "O2:0.21, N2:0.79")
    return gas


def ignition_delay(gas, T, P_atm, phi):
    reactor = pt.AutoignitionReactor(set_mixture(gas, T, P_atm, phi))
    return reactor.autoignition_time(t_max=20.0)


def sample_states(gas, T, P_atm, phi, n=20):
    """States log-spaced in time through the induction period, then spaced in temperature through ignition."""
    T_burned = set_mixture(gas, T, P_atm, phi).adiabatic_flame_temperature()
    tau = ignition_delay(gas, T, P_atm, phi)
    reactor = pt.AutoignitionReactor(set_mixture(gas, T, P_atm, phi))
    net = pt.PanteraReactorNet([reactor])
    net.atol = 1.0e-18
    states = []
    for t in tau * np.logspace(-4, -0.05, n):
        net.advance(t)
        states.append(reactor.phase.state.copy())
    targets = list(T + (T_burned - T) * np.linspace(0.05, 0.9, n))
    while targets and net.time < 20.0:
        net.step()
        while targets and reactor.T >= targets[0]:
            states.append(reactor.phase.state.copy())
            targets.pop(0)
    return states


def relation_matrix(gas, state):
    """r[A, B], the paper's Eq. (4): the share of A's production that involves B."""
    gas.state = state
    nu = gas.product_stoich_coeffs - gas.reactant_stoich_coeffs
    # delta[B, i] = 1 if reaction i involves B as a reactant or product (third bodies excluded)
    delta = (gas.product_stoich_coeffs + gas.reactant_stoich_coeffs) > 0
    contrib = np.abs(nu * gas.net_rates_of_progress)
    total = contrib.sum(axis=1)[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(total > 0, (contrib @ delta.T) / total, 0.0)


def skeletal_species(gas, relations, eps, start=START):
    """Union over sample points of every species reachable from the starting set along edges r >= eps."""
    keep = set()
    for r in relations:
        reached = set()
        stack = [gas.species_index(s) for s in start]
        while stack:
            a = stack.pop()
            if a not in reached:
                reached.add(a)
                stack.extend(np.flatnonzero(r[a] >= eps))
        keep |= reached
    return [gas.species_name(k) for k in sorted(keep)]


def plot(eps_values, counts, delays, filename):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 4, figsize=(14, 4.2))
    ax = axes[0]
    ax.step(eps_values, counts, where="post", color="#257de0", lw=2)
    ax.axvline(EPS, color="gray", ls="--", lw=1)
    ax.set(xscale="log", xlabel="Threshold ε", ylabel="Species in skeletal mechanism")
    ax.set_title("Species against threshold")
    colors = ["#257de0", "#f47230", "#00b894"]
    for ax, phi in zip(axes[1:], [0.6, 1.0, 1.5]):
        for P, color in zip(REDUCE_P_ATM, colors):
            T, detailed, skeletal = delays[phi, P]
            ax.plot(T, detailed, color=color, lw=2, label=f"{P:g} atm")
            ax.plot(T, skeletal, ls="none", marker="o", ms=5, mfc="none", mec="0.15")
        ax.set(yscale="log", xlabel="Initial temperature [K]", title=f"φ = {phi}")
    axes[1].set_ylabel("Ignition delay [s]")
    axes[1].plot(
        [], [], ls="none", marker="o", mfc="none", mec="0.15", label="skeletal"
    )
    axes[1].legend(frameon=False)
    for ax in axes:
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(work_dir="qin2000", n_T=9, plot_file=None):
    original = download(work_dir)
    path = convert(patch(original, work_dir), work_dir)
    detailed = pt.Solution(str(path))
    print(f"Detailed: {detailed.n_species} species, {detailed.n_reactions} reactions")

    states = [
        s
        for P in REDUCE_P_ATM
        for phi in REDUCE_PHI
        for T in REDUCE_T
        for s in sample_states(detailed, T, P, phi)
    ]
    relations = [relation_matrix(detailed, s) for s in states]
    print(f"Sampled {len(states)} states")

    eps_values = np.logspace(-2, 0, 61)
    counts = [len(skeletal_species(detailed, relations, e)) for e in eps_values]
    for e, c in zip(eps_values[::6], counts[::6]):
        print(f"eps = {e:5.3f}: {c} species")

    species = skeletal_species(detailed, relations, EPS)
    skeletal = pt.subset_mechanism(str(path), species)
    print(
        f"Skeletal at eps = {EPS}: {skeletal.n_species} species, {skeletal.n_reactions} reactions"
    )
    print("Removed:", ", ".join(sorted(set(detailed.species_names) - set(species))))

    print("Ignition delay [s], difference = (skeletal - detailed) / detailed")
    delays = {}
    for phi in [0.6, 1.0, 1.5]:
        for P in REDUCE_P_ATM:
            T = np.linspace(1000.0, 1800.0, n_T)
            a = [ignition_delay(detailed, t, P, phi) for t in T]
            b = [ignition_delay(skeletal, t, P, phi) for t in T]
            delays[phi, P] = T, a, b
            worst = max(abs(y / x - 1) for x, y in zip(a, b))
            print(f"phi = {phi}, {P:4g} atm: largest difference {worst:.1%}")

    if plot_file:
        plot(eps_values, counts, delays, plot_file)
    return detailed, skeletal, delays


if __name__ == "__main__":
    main(plot_file="ethylene_skeletal_mechanism.png")
