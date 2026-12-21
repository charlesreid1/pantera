"""
Oxidative coupling of methane over Mn/Na2WO4/SiO2 with detailed gas-phase and
surface chemistry, after Karakaya, Zhu, Loebick, Weissman, and Kee (2018):
the paper's 39 gas reactions and 26 surface steps written into Cantera, in a
packed bed of reactor cells with axial conduction, against the paper's Fig. 5.
"""

import cantera as ct
import numpy as np

import pantera as pt

# Table 3: gas-phase reactions. Equation, A [cm, mol, s], E [kJ/mol]; the temperature exponent is 0 throughout.
TABLE_3 = [
    ("CH4 + O2 <=> CH3 + HO2", 1.83e15, 193.86),
    ("CH4 + H <=> CH3 + H2", 6.34e13, 85.17),
    ("CH4 + O <=> CH3 + OH", 9.27e13, 33.83),
    ("CH4 + OH <=> CH3 + H2O", 7.43e15, 41.43),
    ("CH4 + HO2 <=> CH3 + H2O2", 9.01e13, 59.61),
    ("CH3 + O2 <=> CH3O + O", 5.08e13, 91.00),
    ("CH3 + O2 <=> CH2O + OH", 3.59e14, 73.66),
    ("CH3 + HO2 <=> CH3O + OH", 4.85e14, 0.00),
    ("CH3 + CH3 + M <=> C2H6 + M", 1.00e24, 85.00),
    ("CH3O + M <=> CH2O + H + M", 6.58e23, 35.0),  # printed without the H atom
    ("CH2O + OH <=> HCO + H2O", 5.80e13, 5.00),
    ("CH2O + HO2 <=> HCO + H2O2", 9.17e13, 10.12),
    ("CH2O + CH3 <=> HCO + CH4", 1.00e13, 75.03),
    ("HCO + M <=> CO + H + M", 9.80e16, 10.36),
    ("HCO + O2 <=> CO + HO2", 8.71e15, 0.00),
    ("CO + HO2 <=> CO2 + OH", 5.08e13, 58.34),  # printed with an unbalanced + M on the right
    ("C2H6 + H <=> C2H5 + H2", 1.10e14, 115.70),
    ("C2H6 + OH <=> C2H5 + H2O", 8.45e13, 37.16),
    ("C2H6 + CH3 <=> C2H5 + CH4", 1.39e13, 52.73),
    ("C2H5 + HO2 <=> CH3 + CH2O + OH", 5.48e13, 0.0),
    ("C2H5 + M <=> C2H4 + H + M", 9.96e21, 152.66),
    ("C2H5 + O2 <=> C2H4 + HO2", 5.35e12, 93.20),
    ("C2H4 + O2 <=> C2H3 + HO2", 1.81e13, 134.55),
    ("C2H4 + H <=> C2H3 + H2", 3.50e11, 58.70),
    ("C2H4 + OH <=> C2H3 + H2O", 9.12e13, 34.70),
    ("C2H4 + CH3 <=> C2H3 + CH4", 3.99e14, 71.46),
    ("C2H4 + OH <=> CH3 + CH2O", 2.72e13, 0.00),
    ("C2H3 + M <=> C2H2 + H + M", 4.21e18, 126.44),
    ("C2H3 + O2 <=> C2H2 + HO2", 9.00e13, 35.00),
    ("C2H3 + O2 <=> CH2O + HCO", 9.50e13, 40.00),
    ("C2H5 + CH3 <=> C3H8", 7.00e13, 0.00),
    ("C3H8 + H <=> C3H7 + H2", 9.00e15, 22.0),
    ("C2H4 + CH3 <=> C3H7", 6.00e14, 29.00),
    ("C3H7 <=> C3H6 + H", 6.50e16, 36.00),
    ("O2 + H <=> OH + O", 2.20e14, 70.30),
    ("O2 + H + M <=> HO2 + M", 1.39e17, 70.0),
    ("HO2 + HO2 <=> O2 + OH + OH", 8.00e10, 0.00),
    ("H2O2 + M <=> OH + OH + M", 1.27e17, 189.36),
    ("C2H6 <=> C2H5 + H", 4.00e16, 378.51),
]

# Table 4: surface reactions on one site type, Mn(s). Equation, rate type, A [cm, mol, s] or sticking
# coefficient, E [kJ/mol], change of E per unit O(s) coverage [kJ/mol]. Step 27, 4 HO2 => 3 O2 + 2 H2O,
# has no surface species and is left out.
SITE_DENSITY = 4.57e-11  # mol/cm^2
TABLE_4 = [
    ("O2 + 2 Mn(s) => 2 O(s)", "sticking", 0.3, 0.0, 0.0),
    ("2 O(s) => O2 + 2 Mn(s)", "rate", 5.39e19, 70.70, -110.0),  # printed "M(s) + Mn(s)"
    ("CH4 + O(s) => CH3 + OH(s)", "rate", 2.85e4, 134.40, -110.0),
    ("CH3 + OH(s) => CH4 + O(s)", "rate", 1.91e13, 85.0, 0.0),
    ("C2H4 + O(s) => C2H3 + OH(s)", "rate", 7.40e12, 130.40, 0.0),  # printed with H(s) for O(s)
    ("C2H3 + OH(s) => C2H4 + O(s)", "rate", 5.42e13, 90.10, 0.0),  # printed with H(s) for O(s)
    ("C2H6 + O(s) => C2H5 + OH(s)", "rate", 1.35e13, 126.20, 0.0),
    ("C2H5 + OH(s) => C2H6 + O(s)", "rate", 1.37e13, 98.50, 0.0),
    ("2 OH(s) => H2O(s) + O(s)", "rate", 2.25e19, 190.30, 0.0),
    ("H2O(s) + O(s) => 2 OH(s)", "rate", 7.17e18, 138.20, 0.0),
    ("H2O(s) => H2O + Mn(s)", "rate", 2.10e14, 54.20, 0.0),
    ("H2O + Mn(s) => H2O(s)", "sticking", 0.0352, 0.0, 0.0),
    ("CH3 + O(s) => CH3O(s)", "rate", 3.30e9, 0.0, 0.0),
    ("CH3O(s) => CH3 + O(s)", "rate", 2.24e10, 144.60, 0.0),
    ("CH3O(s) + O(s) => CH2O(s) + OH(s)", "rate", 1.72e22, 0.0, 0.0),
    ("CH2O(s) + OH(s) => CH3O(s) + O(s)", "rate", 1.69e21, 145.90, 0.0),
    ("CH2O(s) + O(s) => CHO(s) + OH(s)", "rate", 1.69e21, 55.10, 0.0),
    ("CHO(s) + OH(s) => CH2O(s) + O(s)", "rate", 1.75e21, 132.60, 0.0),
    ("CHO(s) + O(s) => CO(s) + OH(s)", "rate", 8.72e23, 5.70, 0.0),
    ("CO(s) + OH(s) => CHO(s) + O(s)", "rate", 1.81e21, 133.90, 0.0),
    ("CO(s) + O(s) => CO2(s) + Mn(s)", "rate", 4.81e22, 0.0, 0.0),
    ("CO2(s) + Mn(s) => CO(s) + O(s)", "rate", 5.39e23, 185.3, 0.0),
    ("CO + Mn(s) => CO(s)", "sticking", 2.50e-6, 0.0, 0.0),
    ("CO(s) => CO + Mn(s)", "rate", 3.81e13, 25.40, 0.0),
    ("CO2 + Mn(s) => CO2(s)", "sticking", 3.30e-6, 0.0, 0.0),  # footnote names reaction 26
    ("CO2(s) => CO2 + Mn(s)", "rate", 6.50e13, 90.90, 0.0),
]
SURFACE_SPECIES = {
    "Mn(s)": "Mn: 1", "O(s)": "Mn: 1, O: 1", "OH(s)": "Mn: 1, O: 1, H: 1", "H2O(s)": "Mn: 1, O: 1, H: 2",
    "CH3O(s)": "Mn: 1, C: 1, H: 3, O: 1", "CH2O(s)": "Mn: 1, C: 1, H: 2, O: 1",
    "CHO(s)": "Mn: 1, C: 1, H: 1, O: 1", "CO(s)": "Mn: 1, C: 1, O: 1", "CO2(s)": "Mn: 1, C: 1, O: 2",
}
GRI_SPECIES = ["O2", "H2O", "CO", "CO2", "CH4", "CH2O", "C2H2", "C2H4", "C2H6", "C3H8", "H2O2",
               "H", "O", "OH", "HO2", "CH3", "HCO", "CH3O", "C2H5", "C2H3", "H2", "N2"]
NASA_SPECIES = {"C3H6,propylene": "C3H6", "C3H7,n-propyl": "C3H7"}

# Table 5 and Section 3: the reactor
TUBE_DIAMETER = 0.03175  # m
BED_LENGTH = 0.16  # m
POROSITY = 0.33
CATALYST_AREA = 1.6e4 * 100  # m^2 of catalyst per m^3 of bed (1.6e4 1/cm)
CONDUCTIVITY = (1 - POROSITY) * 1.1  # W/m/K, solid fraction times the catalyst conductivity
FEED = "CH4:0.320, O2:0.064, N2:0.616"  # CH4/O2 = 5, Section 6.2
FEED_FLOW = 300e-6 / 60  # m^3/s at 298.15 K and 1 bar
U_FURNACE = 2.0  # W/m^2/K, bed-to-furnace heat transfer, assumed
TUBE_AREA = np.pi * TUBE_DIAMETER**2 / 4

# Fig. 5 readings, experiment at CH4/O2 = 5: furnace temperature [C] against percent
FIGURE_5 = {
    "CH4 conversion": {600: 13.1, 650: 17.5, 700: 20.7, 750: 21.2, 800: 21.0, 850: 19.9},
    "C2H4 selectivity": {600: 2.3, 650: 26.2, 700: 34.7, 750: 38.7, 800: 42.9, 850: 35.1},
    "C2+ yield": {600: 1.5, 650: 8.1, 700: 10.8, 750: 12.0, 800: 11.4, 850: 7.7},
}
# Fig. 4c readings, the paper's model at a 700 C furnace: position in the bed [cm] against bed temperature [C]
FIGURE_4C = {0.0: 805.0, 0.5: 817.5, 1.0: 822.2, 2.0: 820.8, 3.0: 817.8, 4.0: 814.2, 6.0: 807.0,
             8.0: 797.5, 10.0: 785.0, 12.0: 768.8, 14.0: 746.0, 15.0: 732.2, 16.0: 719.8}


def renamed(species, name):
    data = species.input_data
    data["name"] = name
    return ct.Species.from_dict(data)


def gas_phase():
    """Karakaya's 39 gas reactions among 24 species, with GRI-Mech 3.0 and NASA Glenn thermo."""
    gri = {s.name: s for s in ct.Species.list_from_file("gri30.yaml")}
    nasa = {s.name: s for s in ct.Species.list_from_file("nasa_gas.yaml")}
    species = [gri[s] for s in GRI_SPECIES] + [renamed(nasa[k], v) for k, v in NASA_SPECIES.items()]
    empty = ct.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=[])
    reactions = []
    for equation, A, E in TABLE_3:
        order = len([t for t in equation.split("<=>")[0].split() if t != "+"])  # M counts as one
        units = {1: "1/s", 2: "cm^3/mol/s", 3: "cm^6/mol^2/s"}[order]
        reactions.append(ct.Reaction.from_yaml(
            f"equation: {equation}\nrate-constant: {{A: {A} {units}, b: 0.0, Ea: {E} kJ/mol}}", empty))
    return pt.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=reactions, name="gas")


def surface_phase(gas):
    """Karakaya's 26 surface steps on Mn(s), adjacent to `gas`."""
    species = "\n".join(
        f"- name: {name}\n  composition: {{{comp}}}\n"
        "  thermo: {model: constant-cp, T0: 298.15 K, h0: 0 J/mol, s0: 0 J/mol/K, cp0: 0 J/mol/K}"
        for name, comp in SURFACE_SPECIES.items())
    reactions = []
    for equation, kind, A, E, theta in TABLE_4:
        if kind == "sticking":
            reactions.append(f"- equation: {equation}\n  sticking-coefficient: {{A: {A}, b: 0, Ea: {E} kJ/mol}}")
        else:
            entry = f"- equation: {equation}\n  rate-constant: {{A: {A}, b: 0, Ea: {E} kJ/mol}}"
            if theta:
                entry += f"\n  coverage-dependencies: {{O(s): {{a: 0, m: 0, E: {theta} kJ/mol}}}}"
            reactions.append(entry)
    yaml = f"""
units: {{length: cm, quantity: mol}}
phases:
- name: Mn_surface
  thermo: ideal-surface
  kinetics: surface
  elements: [O, H, C, N, Mn]
  species: [{", ".join(SURFACE_SPECIES)}]
  reactions: all
  site-density: {SITE_DENSITY} mol/cm^2
species:
{species}
reactions:
{chr(10).join(reactions)}
"""
    return pt.Interface(yaml=yaml, name="Mn_surface", adjacent=[gas])


def cell_lengths(n_inlet=20, n_rest=30, first=1e-4, inlet_zone=0.01):
    """Cell lengths [m]: `n_inlet` cells growing geometrically from `first` over the first centimeter, where the
    oxygen is used up, then `n_rest` equal cells over the rest of the bed."""
    edges = np.concatenate([[0.0], np.geomspace(first, inlet_zone, n_inlet),
                            np.linspace(inlet_zone, BED_LENGTH, n_rest + 1)[1:]])
    return np.diff(edges)


class BedCell(pt.PanteraReactorNet):
    """
    One cell of the packed bed: a stirred reactor holding the cell's gas volume and catalyst
    area, fed from the upstream cell's outlet, draining to the next cell. With T=None the
    cell's energy equation is on and the cell exchanges heat with the furnace through the
    tube wall; with a temperature T the cell is held at T.
    """

    def __init__(self, gas, surf, upstream_state, mdot, dz, T_furnace, T=None, catalyst=True, U=U_FURNACE):
        gas.TPY = upstream_state
        self.mdot = mdot
        self.inlet = ct.Reservoir(gas)
        if T is not None:
            gas.TP = T, gas.P
        self.cell = ct.IdealGasReactor(gas, volume=POROSITY * TUBE_AREA * dz, energy="off" if T else "on")
        if catalyst:
            surf.TP = gas.T, gas.P
            ct.ReactorSurface(surf, self.cell, A=CATALYST_AREA * TUBE_AREA * dz)
        self.outlet = ct.Reservoir(gas)
        feed = ct.MassFlowController(self.inlet, self.cell, mdot=mdot)
        ct.PressureController(self.cell, self.outlet, primary=feed, K=1e-5)
        if T is None:
            wall_gas = ct.Solution(thermo="ideal-gas", species=[gas.species("N2")])
            wall_gas.TPX = T_furnace, ct.one_atm, "N2:1"
            self.furnace = ct.Reservoir(wall_gas)
            ct.Wall(self.cell, self.furnace, A=np.pi * TUBE_DIAMETER * dz, U=U)
        super().__init__([self.cell])

    def settle(self, residence_times=50):
        """Advance the cell 50 residence times, long past the time the cell takes to reach steady state."""
        self.advance(residence_times * self.cell.mass / self.mdot)


def feed_state(gas, T_furnace):
    """Feed mass flow [kg/s] and the feed state at the furnace temperature."""
    gas.TPX = 298.15, 1e5, FEED
    mdot = FEED_FLOW * gas.density
    gas.TPX = T_furnace, ct.one_atm, FEED
    return mdot, gas.TPY


def march(gas, surf, T_furnace, dz, temperatures=None, catalyst=True):
    """
    Solve the cells one after another, inlet to outlet, each to its own steady state.
    Without `temperatures` each cell's energy equation runs with heat loss to the furnace,
    and no heat passes between cells. With `temperatures` each cell is held at its own
    temperature. Return the cell states (T, P, Y) and the heat each cell's chemistry
    releases at the cell temperature [W].
    """
    mdot, state = feed_state(gas, T_furnace)
    surf.TP = T_furnace, ct.one_atm
    surf.coverages = "O(s): 0.5, Mn(s): 0.5"
    states, heat = [], []
    for i, length in enumerate(dz):
        T = None if temperatures is None else temperatures[i]
        cell = BedCell(gas, surf, state, mdot, length, T_furnace, T=T, catalyst=catalyst)
        cell.settle()
        out = cell.cell.phase
        T_cell, Y_out = out.T, out.Y.copy()
        gas.TPY = T_cell, out.P, state[2]
        h_in = gas.enthalpy_mass
        gas.TPY = T_cell, out.P, Y_out
        heat.append(mdot * (h_in - gas.enthalpy_mass))
        state = (T_cell, out.P, Y_out)
        states.append(state)
    return states, np.array(heat), mdot


def energy_profile(gas, states, heat, mdot, dz, T_furnace, U=U_FURNACE):
    """
    Solve the steady energy balance of the cell chain for the cell temperatures, given each
    cell's chemical heat release: convection from the upstream cell, conduction to both
    neighbors, heat transfer to the furnace. A tridiagonal linear system.
    """
    n = len(dz)
    cp = []
    for T, P, Y in states:
        gas.TPY = T, P, Y
        cp.append(gas.cp_mass)
    cp = np.array(cp)
    k = CONDUCTIVITY * TUBE_AREA / (0.5 * (dz[:-1] + dz[1:]))  # W/K between neighboring cells
    wall = U * np.pi * TUBE_DIAMETER * dz  # W/K to the furnace
    A = np.zeros((n, n))
    b = heat + wall * T_furnace
    for i in range(n):
        A[i, i] = mdot * cp[i] + wall[i]
        if i == 0:
            b[i] += mdot * cp[i] * T_furnace  # feed enters at the furnace temperature
        else:
            A[i, i - 1] -= mdot * cp[i]
        if i > 0:
            A[i, i] += k[i - 1]
            A[i, i - 1] -= k[i - 1]
        if i < n - 1:
            A[i, i] += k[i]
            A[i, i + 1] -= k[i]
    return np.linalg.solve(A, b)


def split_solve(gas, surf, T_furnace, dz, relax=0.5, tol=0.5, max_iter=60):
    """
    Conduction by operator splitting: start from the one-after-another solution, then alternate
    (1) a species march with every cell held at the current temperature profile, and
    (2) the energy balance with conduction for a new profile, until the profile stops changing.
    """
    states, heat, mdot = march(gas, surf, T_furnace, dz)
    T = np.array([s[0] for s in states])
    history = [T.copy()]
    for iteration in range(max_iter):
        states, heat, mdot = march(gas, surf, T_furnace, dz, temperatures=T)
        T_new = energy_profile(gas, states, heat, mdot, dz, T_furnace)
        change = np.max(np.abs(T_new - T))
        T = (1 - relax) * T + relax * T_new
        history.append(T.copy())
        if change < tol:
            break
    states, heat, mdot = march(gas, surf, T_furnace, dz, temperatures=T)
    return states, history


def inert_zone(gas, surf, states, T_furnace, length=0.10, cell=0.005):
    """
    Extend the bed with inert packing: cells with the bed's porosity and furnace walls but no catalyst,
    fed by the gas leaving the catalyst. Return the states along the inert zone.
    """
    mdot, _ = feed_state(gas, T_furnace)
    state, out = states[-1], []
    for _ in range(int(round(length / cell))):
        c = BedCell(gas, surf, state, mdot, cell, T_furnace, catalyst=False)
        c.settle()
        o = c.cell.phase
        state = (o.T, o.P, o.Y.copy())
        out.append(state)
    return out


def performance(gas, states):
    """Methane conversion, C2H4 selectivity, C2+ yield, and COx selectivity [%] at the bed outlet."""
    T, P, Y = states[-1]
    gas.TPY = T, P, Y
    out = {s: (gas[s].X[0] if s in gas.species_names else 0.0)
           for s in ("CH4", "C2H4", "C2H6", "C3H6", "C3H8", "CO", "CO2", "N2")}
    gas.TPX = 298.15, 1e5, FEED
    scale = gas["N2"].X[0] / out["N2"]  # moles out per mole fed, by the nitrogen balance
    ch4_in = gas["CH4"].X[0]
    converted = ch4_in - out["CH4"] * scale
    carbon = {"C2H4": 2, "C2H6": 2, "C3H6": 3, "C3H8": 3, "CO": 1, "CO2": 1}
    S = {s: 100 * c * out[s] * scale / converted for s, c in carbon.items()}
    X = 100 * converted / ch4_in
    return {"CH4 conversion": X, "C2H4 selectivity": S["C2H4"],
            "C2+ yield": X * (S["C2H4"] + S["C2H6"] + S["C3H6"] + S["C3H8"]) / 100,
            "COx selectivity": S["CO"] + S["CO2"]}


def profile(gas, states, species):
    """Mole fraction of `species` in each cell (zero if the gas phase lacks the species)."""
    if species not in gas.species_names:
        return np.zeros(len(states))
    out = []
    for T, P, Y in states:
        gas.TPY = T, P, Y
        out.append(gas[species].X[0])
    return np.array(out)


def plot_temperature(z, one_by_one, history, filename):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    colors = plt.cm.viridis(np.linspace(0.0, 0.9, len(history)))
    for i, (T, color) in enumerate(zip(history, colors)):
        label = "split solve, start" if i == 0 else ("split solve, converged" if i == len(history) - 1 else None)
        ax.plot(z * 100, T - 273.15, color=color, lw=2.5 if i == len(history) - 1 else 1.2, label=label)
    ax.plot(z * 100, np.array([s[0] for s in one_by_one]) - 273.15, color="#d62728", ls="--", lw=2,
            label="one after another, no conduction")
    x, y = zip(*FIGURE_4C.items())
    ax.plot(x, y, ls="none", marker="o", mfc="none", mec="0.15", label="paper, Fig. 4c (model)")
    ax.axhline(700, color="0.4", lw=1, ls=":", label="furnace")
    ax.set(xlabel="Position in bed [cm]", ylabel="Bed temperature [C]", xlim=(-0.3, 16.3),
           title="Bed temperature at a 700 C furnace, CH4/O2 = 5")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(color="0.9")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def plot_species(gas, z, states, filename):
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for s, color in [("H2O", "#1f3a93"), ("CO2", "#555555"), ("O2", "#d62728"), ("C2H4", "#8e44ad"),
                     ("C2H6", "#7b241c"), ("H2", "#2e86c1"), ("CO", "#117a65")]:
        ax1.plot(z * 100, profile(gas, states, s), color=color, lw=2, label=s)
    ax1.set(xlabel="Position in bed [cm]", ylabel="Mole fraction", title="Products and oxygen", xlim=(0, 16))
    ax1.legend(frameon=False, fontsize=8, ncol=2)
    ax2.plot(z * 100, profile(gas, states, "CH4"), color="#196f3d", lw=2, label="CH4")
    ax2.set(xlabel="Position in bed [cm]", ylabel="CH4 mole fraction", title="Methane", xlim=(0, 16))
    for ax in (ax1, ax2):
        ax.set_xscale("symlog", linthresh=0.5)
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Split solve at a 700 C furnace, CH4/O2 = 5 (position on a scale that stretches the first 0.5 cm)")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def plot_figure5(sweep, filename):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, key in zip(axes, FIGURE_5):
        x, y = zip(*FIGURE_5[key].items())
        ax.plot(x, y, ls="none", marker="o", ms=8, mfc="0.75", mec="0.2", label="paper, Fig. 5 experiment")
        for name, color, ls in [("one after another", "#d62728", "--"), ("split solve", "#257de0", "-")]:
            T = sorted(sweep)
            ax.plot(T, [sweep[t][name][key] for t in T], color=color, ls=ls, lw=2, marker=".", label=name)
        ax.set(xlabel="Furnace temperature [C]", ylabel=f"{key} [%]", title=key)
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def plot_swap(z, cases, filename):
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for (name, (g, states)), color, ls in zip(cases.items(), ["#257de0", "#f47230", "#2e7d32"], ["-", "--", "-."]):
        ax1.plot(z * 100, profile(g, states, "O2"), color=color, ls=ls, lw=2, label=name)
        c2 = profile(g, states, "C2H4") + profile(g, states, "C2H6")
        ax2.plot(z * 100, c2, color=color, ls=ls, lw=2, label=name)
    ax1.set(xlabel="Position in bed [cm]", ylabel="O2 mole fraction", title="Oxygen along the bed")
    ax2.set(xlabel="Position in bed [cm]", ylabel="C2H4 + C2H6 mole fraction", title="C2 products along the bed")
    for ax in (ax1, ax2):
        ax.set_xscale("symlog", linthresh=0.5)
        ax.set_xlim(0, 16)
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Isothermal beds at 700 C: which mechanism does the work")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(plot_dir=None, temperatures=(600, 650, 700, 750, 800, 850)):
    import os
    import time

    gas = gas_phase()
    surf = surface_phase(gas)
    print(f"Gas: {gas.n_species} species, {gas.n_reactions} reactions; "
          f"surface: {surf.n_species} species, {surf.n_reactions} reactions")
    dz = cell_lengths()
    z = np.cumsum(dz) - dz / 2

    sweep, detail = {}, {}
    for T_C in temperatures:
        Tf = T_C + 273.15
        t0 = time.time()
        one_by_one, _, _ = march(gas, surf, Tf, dz)
        t1 = time.time()
        split, history = split_solve(gas, surf, Tf, dz)
        t2 = time.time()
        sweep[T_C] = {"one after another": performance(gas, one_by_one), "split solve": performance(gas, split)}
        if T_C == 700:
            detail = dict(one_by_one=one_by_one, split=split, history=history)
        print(f"{T_C} C furnace: one after another {t1 - t0:.1f} s, split solve {t2 - t1:.1f} s "
              f"({len(history) - 1} iterations)")
        for name, states in [("one after another", one_by_one), ("split solve", split)]:
            T = np.array([s[0] for s in states]) - 273.15
            print(f"   {name:17s} " + ", ".join(f"{k} {v:5.1f}%" for k, v in sweep[T_C][name].items())
                  + f", peak {T.max():.0f} C, outlet {T[-1]:.0f} C")

    print("Inert packing after the catalyst, split solve: outlet mole fractions and C2+ yield")
    inert = {}
    for T_C in (700, 800):
        Tf = T_C + 273.15
        split, _ = split_solve(gas, surf, Tf, dz)
        inert[T_C] = (split, inert_zone(gas, surf, split, Tf))
        for name, states in [("end of catalyst", split), ("+ 5 cm inert", inert[T_C][1][:10]),
                             ("+ 10 cm inert", inert[T_C][1])]:
            x = {sp: profile(gas, states, sp)[-1] for sp in ("C2H4", "C2H6", "C3H6", "C3H8")}
            print(f"   {T_C} C {name:16s} C2+ yield {performance(gas, states)['C2+ yield']:5.2f}%, "
                  + ", ".join(f"{sp} {v:.5f}" for sp, v in x.items()) + f", T {states[-1][0] - 273.15:.0f} C")

    print("Split solve iterations at 700 C: largest change in the temperature profile [K]")
    h = detail["history"]
    print("   " + " ".join(f"{np.max(np.abs(b - a)):.1f}" for a, b in zip(h, h[1:])))

    # Which mechanism does the work: isothermal beds at 700 C
    T700 = np.full(len(dz), 973.15)
    gri = pt.Solution("gri30.yaml")
    cases = {
        "Karakaya gas + surface": (gas, march(gas, surf, 973.15, dz, temperatures=T700)[0]),
        "Karakaya gas, no catalyst": (gas, march(gas, surf, 973.15, dz, temperatures=T700, catalyst=False)[0]),
        "GRI-Mech 3.0 gas + surface": (gri, march(gri, surface_phase(gri), 973.15, dz, temperatures=T700)[0]),
    }
    print("Isothermal beds at 700 C, outlet:")
    for name, (g, states) in cases.items():
        perf = performance(g, states)
        print(f"   {name:27s} CH4 conversion {perf['CH4 conversion']:5.1f}%, C2+ yield {perf['C2+ yield']:5.1f}%, "
              f"O2 left {profile(g, states, 'O2')[-1]:.4f}")

    if plot_dir:
        plot_temperature(z, detail["one_by_one"], detail["history"], os.path.join(plot_dir, "ocm-detailed-temperature.png"))
        plot_species(gas, z, detail["split"], os.path.join(plot_dir, "ocm-detailed-species.png"))
        plot_figure5(sweep, os.path.join(plot_dir, "ocm-detailed-figure5.png"))
        plot_swap(z, cases, os.path.join(plot_dir, "ocm-detailed-mechanisms.png"))
    return sweep, detail, cases


if __name__ == "__main__":
    main(plot_dir=".")
