"""
Oxidative coupling of methane over Sn/Li/MgO catalyst pellets, after Couwenberg's 1995
thesis (Eindhoven University of Technology) and Couwenberg, Chen, and Marin (1996): the
thesis's 39 gas-phase reactions written into Cantera, its catalytic rate law, and a fixed
bed solved with and without concentration gradients across the catalyst pellets.
"""

import json
import os

import cantera as ct
import numpy as np

import pantera as pt

R = 8.314462618  # J/mol/K

# Thesis Table 3.II: equation, A [1/s, m^3/mol/s, or m^6/mol^2/s], E [kJ/mol], and the table's forward
# rate [mol/m^3/s] and affinity over RT at T = 1078 K, p = 400 kPa, CH4/O2 = 4, 12% CH4 and 41% O2 conversion.
TABLE_3_II = [
    ("CH4 + O2 <=> CH3 + HO2", 0.983e7, 193.86, 0.69e0, -1.4),
    ("CH4 + H <=> CH3 + H2", 0.234e9, 51.17, 0.31e2, 0.7),
    ("CH4 + O <=> CH3 + OH", 0.127e10, 33.83, 0.72e0, 8.4),
    ("CH4 + OH <=> CH3 + H2O", 0.743e9, 41.43, 0.56e2, 3.2),
    ("CH4 + HO2 <=> CH3 + H2O2", 0.401e8, 99.61, 0.14e2, 2.4),
    ("CH3 + O2 <=> CH3O + O", 0.308e9, 141.00, 0.11e0, 20.9),
    ("CH3 + O2 <=> CH2O + OH", 0.459e8, 103.66, 0.11e1, 38.4),
    ("CH3 + HO2 <=> CH3O + OH", 0.885e8, 0.0, 0.29e2, 30.8),
    ("CH3 + CH3 (+M) <=> C2H6 (+M)", 0.650e8, 0.0, 0.12e2, 4.8),
    ("CH3O + M <=> CH2O + H + M", 0.258e15, 115.00, 0.31e2, 3.4),
    ("CH2O + OH <=> HCO + H2O", 0.580e9, 5.00, 0.13e1, 9.1),
    ("CH2O + HO2 <=> HCO + H2O2", 0.417e7, 40.12, 0.57e0, 8.3),
    ("CH2O + CH3 <=> HCO + CH4", 0.700e8, 25.03, 0.30e2, 5.9),
    ("HCO + M <=> CO + H + M", 0.280e10, 64.36, 0.33e2, 4.8),
    ("HCO + O2 <=> CO + HO2", 0.171e6, 0.0, 0.33e0, 9.1),
    ("CO + HO2 <=> CO2 + OH", 0.308e9, 107.34, 0.26e1, 36.3),
    ("C2H6 + H <=> C2H5 + H2", 0.910e9, 51.70, 0.15e1, 2.2),
    ("C2H6 + OH <=> C2H5 + H2O", 0.545e9, 17.16, 0.80e1, 4.6),
    ("C2H6 + CH3 <=> C2H5 + CH4", 0.239e8, 64.73, 0.31e1, 1.5),
    ("C2H5 + HO2 <=> CH3 + CH2O + OH", 0.948e7, 0.0, 0.27e0, 33.5),
    ("C2H5 (+M) <=> C2H4 + H (+M)", 0.596e14, 167.66, 0.14e2, 0.5),
    ("C2H5 + O2 <=> C2H4 + HO2", 0.635e7, 53.20, 0.34e1, 4.8),
    ("C2H4 + O2 <=> C2H3 + HO2", 0.281e7, 144.55, 0.62e0, 2.2),
    ("C2H4 + H <=> C2H3 + H2", 0.150e9, 42.70, 0.66e0, 4.3),
    ("C2H4 + OH <=> C2H3 + H2O", 0.612e8, 24.70, 0.38e0, 6.7),
    ("C2H4 + CH3 <=> C2H3 + CH4", 0.199e6, 51.46, 0.11e0, 3.6),
    ("C2H4 + OH <=> CH3 + CH2O", 0.272e7, 0.0, 0.27e0, 3.7),
    ("C2H3 (+M) <=> C2H2 + H (+M)", 0.121e16, 176.44, 0.12e0, -2.1),
    ("C2H3 + O2 <=> C2H2 + HO2", 0.500e7, 0.0, 0.11e1, 2.2),
    ("C2H3 + O2 <=> CH2O + HCO", 0.550e7, 0.0, 0.12e1, 44.4),
    ("C2H5 + CH3 <=> C3H8", 0.800e7, 0.0, 0.13e0, 5.2),
    ("C3H8 + H <=> C3H7 + H2", 0.900e9, 32.00, 0.90e-1, 2.0),
    ("C2H4 + CH3 <=> C3H7", 0.300e6, 29.00, 0.21e1, 0.2),
    ("C3H7 <=> C3H6 + H", 0.150e16, 156.00, 0.15e1, 0.1),
    ("O2 + H <=> OH + O", 0.220e9, 70.30, 0.61e0, 19.4),
    ("O2 + H + M <=> HO2 + M", 0.139e6, 0.0, 0.44e2, 4.3),
    ("HO2 + HO2 <=> O2 + OH + OH", 0.200e7, 0.0, 0.11e1, 25.0),
    ("H2O2 + M <=> OH + OH + M", 0.127e12, 199.36, 0.13e2, 21.2),
    ("C2H6 <=> C2H5 + H", 0.400e17, 378.51, 0.73e-2, -4.2),
]
# Appendix 3.I: k/k_inf = a C_M / (1 + a C_M) with a(T) in m^3/mol. Table 3.II gives k_inf for
# reactions 9 and 21 and the low-pressure k0 for reaction 28.
FALLOFF = {
    9: (lambda T: 24.4 - 3.73e-2 * T + 1.46e-5 * T**2, "k_inf"),
    21: (lambda T: 11.8 - 2.79e-2 * T + 2.25e-5 * T**2 - 6.17e-9 * T**3, "k_inf"),
    28: (lambda T: 6.27 - 7.83e-3 * T + 2.75e-6 * T**2, "k0"),
}
EFFICIENCIES = {"H2O": 6.5, "O2": 0.4, "CO": 0.75, "CO2": 1.5}  # third-body efficiencies, H2 = 1
GRI_SPECIES = ["H2", "H2O", "H2O2", "O2", "CH4", "CH2O", "CO", "CO2", "C2H2", "C2H4", "C2H6", "C3H8",
               "H", "O", "OH", "HO2", "HCO", "CH3O", "CH3", "C2H3", "C2H5"]
NASA_SPECIES = {"C3H6,propylene": "C3H6", "C3H7,n-propyl": "C3H7"}

# Thesis Table 6.IV, with the pre-exponential factors of steps 2, 3, 4, and 8 from the text of Section
# 6.2.4: A [m3_g/mol for 1 and 9, m3_g/m3_p/s for 2, 3, 4, 6, 8, mol/m3_p/s for 5, m3_g/m2/s for 10],
# E or the enthalpy of adsorption [kJ/mol].
TABLE_6_IV = {1: (2.6e-3, -11.8), 2: (1.85e9, 123.1), 3: (1.35e9, 108.1), 4: (1.40e9, 127.8),
              5: (6.9e9, 152.7), 6: (3.6e6, 0.0), 8: (1.91e9, 93.7), 9: (5.0e-5, -108.4), 10: (1.0e-2, 0.0)}
# Global catalytic reaction paths of Couwenberg et al. (1996), Table 2, per unit path rate
PATHS = {
    "a": {"CH4": -4, "O2": -1, "CH3": 4, "H2O": 2},
    "b": {"C2H6": -4, "O2": -1, "C2H5": 4, "H2O": 2},
    "c": {"C2H4": -4, "O2": -1, "C2H3": 4, "H2O": 2},
    "d": {"CO": -2, "O2": -1, "CO2": 2},
    "e": {"CH3": -4, "O2": -7, "CO2": 4, "H2O": 6},
    "10": {"HO2": -4, "O2": 3, "H2O": 2},
}

# Thesis Tables 2.II and 5.III: the diluted bed and the lined-out Sn/Li/MgO pellets
EPS_B = 0.45      # bed porosity
DILUTION = 0.90   # volume of inert pellets per volume of all pellets
EPS_C = 0.27      # pellet porosity
TORTUOSITY = 5.0
RHO_P = 2300.0    # pellet density, kg/m^3
S_G = 2800.0      # specific surface area, m^2/kg
D_PELLET = 2.5e-4  # m

# Thesis Table 4.II, the example condition, with its measured conversions [%], and Table 4.III, the
# thesis model's concentrations at the center of a pellet at the bed outlet [mol/m^3]
TABLE_4_II = {"T": 973.0, "P": 117e3, "CH4/O2": 3.7, "W/F": 3.8, "X_CH4": 8.1, "X_O2": 29.6}
TABLE_4_III = {"O2": 2.1, "C2H6": 0.19, "CH2O": 1.0e-3, "CH3": 5.9e-4, "HO2": 8.0e-6, "H": 8.3e-7}
# Measured points read from the thesis's Figures 5.7, 5.8, and 5.9 [%]
FIGURE_5_7 = {"T": 973.0, "P": 200e3, "CH4/O2": 4.0, "W/F": [2.0, 4.0, 6.0, 8.0],
              "X_CH4": [6.5, 8.8, 10.8, 11.8], "X_O2": [27.7, 39.3, 47.3, 53.3],
              "S_C2H6": [32.5, 30.6, 28.4, 27.4], "S_C2H4": [7.8, 12.1, 15.1, 17.1],
              "S_CO": [11.2, 7.9, 7.0, 5.3], "S_CO2": [47.8, 48.3, 47.8, 48.3]}
FIGURE_5_8 = {"P": 132e3, "CH4/O2": 6.0, "W/F": 2.0, "T": [948.0, 973.0, 998.0, 1023.0],
              "X_CH4": [3.0, 4.7, 7.8, 10.5], "X_O2": [19.1, 28.3, 40.0, 55.2],
              "S_C2+": [47.5, 54.9, 63.3, 69.3], "S_COx": [52.6, 45.0, 36.7, 30.5]}
FIGURE_5_9 = {"T": 998.0, "P": 127e3, "W/F": 2.0, "CH4/O2": [2.0, 3.8, 6.4, 9.35, 12.0],
              "X_CH4": [10.9, 8.9, 7.3, 7.1, None], "X_O2": [23.9, 32.1, 40.1, 48.1, 55.8],
              "S_C2+": [46.4, 57.1, 67.2, 70.1, 69.9], "S_COx": [53.5, 42.8, 32.8, 29.6, 30.0]}
# Couwenberg et al. (1996) Table 4: HO2 at the center of the interstitial gas [mol/m^3] against pellet diameter [m]
TABLE_4_1996 = {1.0e-4: 2.5e-5, 2.0e-4: 3.3e-5, 2.5e-4: 3.7e-5, 3.0e-4: 4.0e-5, 4.0e-4: 4.7e-5}


def fit_arrhenius(a, T=np.linspace(900.0, 1200.0, 31)):
    """Least-squares fit of a(T) = b T^n exp(-E/RT); return b, n, and E [J/mol]."""
    M = np.column_stack([np.ones_like(T), np.log(T), -1.0 / (R * T)])
    (lnb, n, E), *_ = np.linalg.lstsq(M, np.log(a(T)), rcond=None)
    return np.exp(lnb), n, E


def gas_phase():
    """Table 3.II as a Cantera Solution, with GRI-Mech 3.0 thermo and transport and NASA Glenn thermo for C3H6 and C3H7."""
    gri = {s.name: s for s in ct.Species.list_from_file("gri30.yaml")}
    nasa = {s.name: s for s in ct.Species.list_from_file("nasa_gas.yaml")}
    species = [dict(gri[name].input_data) for name in GRI_SPECIES]
    for old, new in NASA_SPECIES.items():
        # nasa_gas.yaml has no transport data; propane's stands in for propene and n-propyl
        species.append({**nasa[old].input_data, "name": new, "transport": gri["C3H8"].input_data["transport"]})
    reactions = []
    for number, (equation, A, E, _, _) in enumerate(TABLE_3_II, start=1):
        rate = {"A": A, "b": 0.0, "Ea": E}
        if number in FALLOFF:
            a, given = FALLOFF[number]
            b, n, Ea = fit_arrhenius(a)  # k0 / k_inf = a(T)
            if given == "k_inf":
                low, high = {"A": A * b, "b": n, "Ea": E + Ea / 1e3}, rate
            else:
                low, high = rate, {"A": A / b, "b": -n, "Ea": E - Ea / 1e3}
            reactions.append({"equation": equation, "type": "falloff", "low-P-rate-constant": low,
                              "high-P-rate-constant": high, "efficiencies": EFFICIENCIES})
        elif " M " in f" {equation} ":
            reactions.append({"equation": equation, "type": "three-body", "rate-constant": rate,
                              "efficiencies": EFFICIENCIES})
        else:
            reactions.append({"equation": equation, "rate-constant": rate})
    document = {
        "units": {"length": "m", "quantity": "mol", "activation-energy": "kJ/mol"},
        "phases": [{"name": "gas", "thermo": "ideal-gas", "elements": ["O", "H", "C"],
                    "species": [s["name"] for s in species], "kinetics": "gas", "reactions": "all",
                    "transport": "mixture-averaged", "state": {"T": 973.0, "P": 1e5}}],
        "species": species,
        "reactions": reactions,
    }
    # JSON is valid YAML; Cantera's input data converts to plain dicts
    return pt.Solution(yaml=json.dumps(document, default=dict))


def rate_check(gas):
    """
    Run Table 3.II's gas phase at the table's stated point (1078 K, 400 kPa, CH4/O2 = 4) in a
    constant-pressure Pantera network until 41% of the oxygen is converted, and return the methane
    conversion there with Cantera's forward rates [mol/m^3/s] and affinities over RT for every reaction.
    """
    gas.TPX = 1078.0, 400e3, {"CH4": 4.0, "O2": 1.0}
    reactor = ct.IdealGasConstPressureReactor(gas, energy="off", clone=False)
    net = pt.PanteraReactorNet([reactor])
    moles = lambda: reactor.mass / gas.mean_molecular_weight * gas.X
    N0 = moles()
    i_O2, i_CH4 = gas.species_index("O2"), gas.species_index("CH4")
    net.advance_until(lambda r: 1 - moles()[i_O2] / N0[i_O2] > 0.41, t_max=10.0)
    X_CH4 = 1 - moles()[i_CH4] / N0[i_CH4]
    forward = gas.forward_rates_of_progress * 1e3
    affinity = np.log(forward / (gas.reverse_rates_of_progress * 1e3))
    return X_CH4, forward, affinity


class Kinetics:
    """Gas-phase rates from Cantera and the thesis's catalytic rate law, both in mol/m^3/s from concentrations in mol/m^3."""

    def __init__(self, gas):
        self.gas = gas
        self.index = {name: gas.species_index(name) for name in gas.species_names}
        self.nu = {path: np.zeros(gas.n_species) for path in PATHS}
        for path, stoichiometry in PATHS.items():
            for name, v in stoichiometry.items():
                self.nu[path][self.index[name]] = v
        self.catalytic_species = [self.index[s] for s in ("CH4", "O2", "C2H6", "C2H4", "CO", "CO2", "CH3", "HO2")]

    def gas_rates(self, T, C):
        """Net production rates of the gas-phase reactions [mol/m3_gas/s]."""
        C = np.maximum(C, 0.0)
        self.gas.TPX = T, C.sum() * R * T, C
        return self.gas.net_production_rates * 1e3

    def coverages(self, T, C):
        """Free sites, O*, and OH* from eqs. 6.4-6.7: O2 and CO2 adsorption in quasi-equilibrium, OH* at steady state."""
        k = {n: A * np.exp(-E * 1e3 / (R * T)) for n, (A, E) in TABLE_6_IV.items()}
        i = self.index
        a = np.sqrt(k[1] * C[i["O2"]])
        c = k[9] * C[i["CO2"]]
        g = (k[2] * C[i["CH4"]] + k[3] * C[i["C2H6"]] + k[4] * C[i["C2H4"]]) / (2 * k[5])
        root_free = (-np.sqrt(g * a) + np.sqrt(g * a + 4 * (1 + a + c))) / (2 * (1 + a + c))
        free = root_free**2
        return k, free, a * free

    def catalytic(self, T, C):
        """Net production rates of the catalytic paths [mol/m3_pellet/s]."""
        C = np.maximum(C, 0.0)
        k, free, theta_O = self.coverages(T, C)
        i = self.index
        rates = {"a": k[2] * C[i["CH4"]] * theta_O / 4, "b": k[3] * C[i["C2H6"]] * theta_O / 4,
                 "c": k[4] * C[i["C2H4"]] * theta_O / 4, "d": k[8] * C[i["CO"]] * theta_O / 2,
                 "e": k[6] * C[i["CH3"]] * theta_O / 4, "10": k[10] * C[i["HO2"]] * S_G * RHO_P / 4}
        return sum(self.nu[p] * r for p, r in rates.items())

    def _jacobian(self, f, C, columns):
        f0 = f(C)
        J = np.zeros((len(C), len(C)))
        for j in columns:
            h = 1e-7 * max(C[j], 1e-9 * C.sum())
            Cp = C.copy()
            Cp[j] += h
            J[:, j] = (f(Cp) - f0) / h
        return J

    def gas_jacobian(self, T, C):
        return self._jacobian(lambda c: self.gas_rates(T, c), np.maximum(C, 0.0), range(len(C)))

    def catalytic_jacobian(self, T, C):
        return self._jacobian(lambda c: self.catalytic(T, c), np.maximum(C, 0.0), self.catalytic_species)


def faces(radius, n, first=1e-6):
    """n cells from the center (0) to `radius`, shrinking geometrically toward `radius` (the gas-pellet interface)."""
    distance = np.geomspace(first, radius, n)[::-1]
    return np.concatenate([[0.0], radius - distance[1:], [radius]])


class Pellet:
    """
    The pellet-scale geometry of eqs. 4.11-4.18: a cylinder of interstitial gas of radius d_v/2 around
    a spherical catalyst pellet of radius d_p/2, each split into finite volumes. Holds the diffusion
    coefficients in methane and the linear transport operator.
    """

    def __init__(self, kinetics, T, P, X, d_p=D_PELLET, n_gas=8, n_pellet=12):
        gas = kinetics.gas
        gas.TPX = T, P, X
        self.D = gas.binary_diff_coeffs[:, kinetics.index["CH4"]].copy()  # Fick's law in methane, m^2/s
        self.De = EPS_C / TORTUOSITY * self.D                               # effective, eq. 2.13
        self.R_p = d_p / 2
        self.R_v = d_p / 3 * EPS_B / (1 - EPS_B)                            # eq. 4.18
        self.n_gas, self.n_pellet, self.ns = n_gas, n_pellet, gas.n_species
        fg, fc = faces(self.R_v, n_gas), faces(self.R_p, n_pellet)
        self.r_gas, self.r_pellet = 0.5 * (fg[1:] + fg[:-1]), 0.5 * (fc[1:] + fc[:-1])
        self.V_gas = fg[1:]**2 - fg[:-1]**2          # cylinder cell volumes over pi per unit length
        self.V_pellet = (fc[1:]**3 - fc[:-1]**3) / 3  # sphere cell volumes over 4 pi
        self.A_gas, self.A_pellet = 2 * fg, fc**2
        self.operator = self._operator()

    def transport(self, y):
        """Diffusion into each cell [mol/m^3/s], per gas volume in the gas cells and per pellet volume in the pellet."""
        Cg, Cc = self.split(y)
        # interface concentration from eq. 4.15 with a_c = (1 - dilution) a_g, and eq. 4.17
        wg = self.D / (self.R_v - self.r_gas[-1])
        wc = (1 - DILUTION) * self.De / (self.R_p - self.r_pellet[-1])
        Cs = (wg * Cg[-1] + wc * Cc[-1]) / (wg + wc)
        out = []
        for C, r, V, A, D, R_out in ((Cg, self.r_gas, self.V_gas, self.A_gas, self.D, self.R_v),
                                      (Cc, self.r_pellet, self.V_pellet, self.A_pellet, self.De, self.R_p)):
            T = np.zeros_like(C)
            flux = A[1:-1, None] * D * np.diff(C, axis=0) / np.diff(r)[:, None]
            T[:-1] += flux
            T[1:] -= flux
            T[-1] += A[-1] * D * (Cs - C[-1]) / (R_out - r[-1])
            out.append(T / V[:, None])
        return np.concatenate([t.ravel() for t in out])

    def _operator(self):
        n = (self.n_gas + self.n_pellet) * self.ns
        return np.column_stack([self.transport(e) for e in np.eye(n)])

    def split(self, y):
        Y = y.reshape(self.n_gas + self.n_pellet, self.ns)
        return Y[:self.n_gas], Y[self.n_gas:]

    def mixed_cup(self, y):
        """Concentrations of the interstitial gas averaged over the cylinder, the gas that leaves the bed."""
        Cg, _ = self.split(y)
        return (Cg * self.V_gas[:, None]).sum(0) / self.V_gas.sum()


def bdf2(residual, jacobian, y0, steps, n_differential):
    """
    March y along `steps` with the second-order backward differentiation formula. The first
    `n_differential` unknowns obey dy/dw = f(y); the rest obey 0 = g(y). `residual(y)` returns f and g
    stacked, and `jacobian(y)` their derivatives. Newton's method solves each step.
    """
    m = n_differential

    def newton(y, base, alpha_h):
        """Solve y - base = alpha_h f(y) for the differential rows and g(y) = 0 for the rest; None on failure."""
        for it in range(40):
            try:
                F = residual(y)
                J = jacobian(y)
                J[:m] *= -alpha_h
                J[:m, :m] += np.eye(m)
            except ct.CanteraError:
                return None
            F[:m] = y[:m] - base[:m] - alpha_h * F[:m]
            dy = np.linalg.solve(J, -F)
            if not np.all(np.isfinite(dy)):
                return None
            y = np.maximum(y + dy, 0.0)
            if np.all(np.abs(dy) < 1e-6 * np.abs(y) + 1e-12):
                return y
        return None

    def backward_euler(y, h, depth=0):
        """Cover a step that Newton could not take in one piece with two backward Euler half steps."""
        new = newton(y.copy(), y, h)
        if new is not None:
            return new
        if depth > 12:
            raise RuntimeError("the bed march failed to converge")
        half = backward_euler(y, h / 2, depth + 1)
        return backward_euler(half, h / 2, depth + 1)

    ys = [np.asarray(y0, float)]
    for s in range(1, len(steps)):
        h = steps[s] - steps[s - 1]
        if s == 1:
            alpha, base = 1.0, ys[-1]
        else:
            ratio = h / (steps[s - 1] - steps[s - 2])
            alpha = (1 + ratio) / (1 + 2 * ratio)
            base = ((1 + ratio)**2 * ys[-1] - ratio**2 * ys[-2]) / (1 + 2 * ratio)
        y = newton(ys[-1].copy(), base, alpha * h)
        ys.append(y if y is not None else backward_euler(ys[-1], h))
    return np.array(ys)


def feed(gas, T, P, ratio, extra=None):
    X = {"CH4": ratio, "O2": 1.0, **(extra or {})}
    gas.TPX = T, P, X
    return X, gas.concentrations * 1e3


def solve_bed(kinetics, T, P, ratio, W_F, gradients=True, d_p=D_PELLET, n_steps=120, n_gas=8, n_pellet=12):
    """
    Solve the isothermal fixed bed from the inlet to W/F_t0 = `W_F` [kg s/mol]. With `gradients` the
    unknowns are the concentrations in every gas and pellet cell (eqs. 4.11-4.17); without them, one
    concentration vector holds for the gas and the pellets alike. Return the steps, the gas leaving each
    step [mol/m^3], and, with gradients, the Pellet and the full states.
    """
    X, C0 = feed(kinetics.gas, T, P, ratio)
    ns = len(C0)
    steps = np.concatenate([[0.0], np.geomspace(1e-7, W_F, n_steps)])
    to_bed = P / (R * T) / ((1 - EPS_B) * (1 - DILUTION) * RHO_P)  # d/dw per unit rate in a bed volume
    if not gradients:
        def residual(C):
            Rg = kinetics.gas_rates(T, C)
            return to_bed * (EPS_B * Rg + (1 - EPS_B) * (1 - DILUTION) * (EPS_C * Rg + kinetics.catalytic(T, C)))

        def jacobian(C):
            Jg = kinetics.gas_jacobian(T, C)
            return to_bed * (EPS_B * Jg + (1 - EPS_B) * (1 - DILUTION) * (EPS_C * Jg + kinetics.catalytic_jacobian(T, C)))

        Y = bdf2(residual, jacobian, C0, steps, ns)
        return {"steps": steps, "outlet": Y, "C0": C0}

    pellet = Pellet(kinetics, T, P, X, d_p, n_gas, n_pellet)
    gas_scale = P / (R * T) * EPS_B / ((1 - EPS_B) * (1 - DILUTION) * RHO_P)  # eq. 4.11 in terms of w = W/F_t0
    n_diff = n_gas * ns

    def residual(y):
        Cg, Cc = pellet.split(y)
        T_all = pellet.transport(y)
        Rg = np.array([kinetics.gas_rates(T, c) for c in Cg])
        Rc = np.array([kinetics.catalytic(T, c) + EPS_C * kinetics.gas_rates(T, c) for c in Cc])
        F = T_all + np.concatenate([Rg.ravel(), Rc.ravel()])
        F[:n_diff] *= gas_scale
        return F

    def jacobian(y):
        Cg, Cc = pellet.split(y)
        J = pellet.operator.copy()
        for node, c in enumerate(np.vstack([Cg, Cc])):
            block = slice(node * ns, (node + 1) * ns)
            Jg = kinetics.gas_jacobian(T, c)
            J[block, block] += Jg if node < n_gas else EPS_C * Jg + kinetics.catalytic_jacobian(T, c)
        J[:n_diff] *= gas_scale
        return J

    Y = bdf2(residual, jacobian, np.tile(C0, n_gas + n_pellet), steps, n_diff)
    return {"steps": steps, "outlet": np.array([pellet.mixed_cup(y) for y in Y]), "C0": C0,
            "pellet": pellet, "states": Y}


CARBON = {"C2H6": 2, "C2H4": 2, "C2H2": 2, "C3H8": 3, "C3H6": 3, "CO": 1, "CO2": 1}


def performance(kinetics, C0, C):
    """Conversions and carbon selectivities [%] from feed and outlet concentrations at constant volumetric flow."""
    i = kinetics.index
    converted = C0[i["CH4"]] - C[i["CH4"]]
    S = {name: 100 * n * C[i[name]] / converted for name, n in CARBON.items()}
    return {"X_CH4": 100 * converted / C0[i["CH4"]], "X_O2": 100 * (1 - C[i["O2"]] / C0[i["O2"]]),
            "S_C2H6": S["C2H6"], "S_C2H4": S["C2H4"], "S_CO": S["CO"], "S_CO2": S["CO2"],
            "S_C2+": S["C2H6"] + S["C2H4"] + S["C2H2"] + S["C3H8"] + S["C3H6"], "S_COx": S["CO"] + S["CO2"]}


def at(result, W_F):
    """Outlet concentrations at the step nearest W/F_t0 = `W_F`."""
    return result["outlet"][np.argmin(np.abs(result["steps"] - W_F))]


def plot_rate_check(forward, affinity, filename):
    import matplotlib.pyplot as plt

    table_r = np.array([row[3] for row in TABLE_3_II])
    table_a = np.array([row[4] for row in TABLE_3_II])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))
    ax1.loglog(table_r, forward, "o", color="C0")
    span = [1e-3, 3e2]
    ax1.loglog(span, span, "-", color="0.3", lw=1)
    ax1.loglog(span, [2 * s for s in span], "--", color="0.3", lw=1)
    ax1.set(xlabel="Table 3.II forward rate [mol/m³/s]", ylabel="Cantera forward rate [mol/m³/s]",
            title="Forward rates (solid: equal, dashed: twice the table)")
    ax2.plot(table_a, affinity, "o", color="C1")
    ax2.plot([-10, 50], [-10, 50], "-", color="0.3", lw=1)
    ax2.set(xlabel="Table 3.II affinity / RT", ylabel="Cantera affinity / RT", title="Affinities (line: equal)")
    for ax in (ax1, ax2):
        ax.grid(color="0.9")
    fig.tight_layout()
    fig.savefig(filename, dpi=110)
    plt.close(fig)


def plot_profiles(kinetics, result, filename):
    """Concentration across the interstitial gas and the pellet at the bed outlet, for six species."""
    import matplotlib.pyplot as plt

    pellet = result["pellet"]
    Cg, Cc = pellet.split(result["states"][-1])
    x_gas = pellet.R_p + (pellet.R_v - pellet.r_gas)  # distance from the pellet center, interstitial center at the far end
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.4))
    for ax, name in zip(axes.ravel(), ["O2", "C2H6", "CH2O", "CH3", "HO2", "H"]):
        j = kinetics.index[name]
        ax.plot(pellet.r_pellet * 1e6, Cc[:, j], "-", color="C3", label="pellet")
        ax.plot(x_gas * 1e6, Cg[:, j], "-", color="C0", label="interstitial gas")
        ax.plot([0], [TABLE_4_III[name]], "k*", ms=11, label="thesis Table 4.III")
        ax.axvline(pellet.R_p * 1e6, color="0.6", lw=1)
        ax.set(title=name, xlabel="distance from the pellet center [µm]", ylabel="concentration [mol/m³]")
        ax.grid(color="0.9")
    axes[0, 0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(filename, dpi=110)
    plt.close(fig)


def _style_legend(ax, colors, **kwargs):
    """Legend with one color per quantity and one line style per source."""
    from matplotlib.lines import Line2D

    handles = [Line2D([], [], color=c, lw=2, label=name) for name, c in colors.items()]
    handles += [Line2D([], [], color="0.2", ls="-", label="pellet model"),
                Line2D([], [], color="0.2", ls="--", label="no pellet gradients"),
                Line2D([], [], color="0.2", ls="", marker="o", mec="k", label="measured")]
    ax.legend(handles=handles, fontsize=8, **kwargs)


def plot_space_time(kinetics, with_g, without, filename):
    """Conversions and selectivities against space time at the conditions of thesis Figure 5.7."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    groups = {"X_CH4": "C0", "X_O2": "C1"}, {"S_C2H6": "C0", "S_C2H4": "C1", "S_CO": "C2", "S_CO2": "C3"}
    w = with_g["steps"][1:]
    for result, style in ((with_g, "-"), (without, "--")):
        perf = [performance(kinetics, result["C0"], C) for C in result["outlet"][1:]]
        for ax, colors in zip(axes, groups):
            for key, color in colors.items():
                ax.plot(w, [p[key] for p in perf], style, color=color)
    for ax, colors in zip(axes, groups):
        for key, color in colors.items():
            ax.plot(FIGURE_5_7["W/F"], FIGURE_5_7[key], "o", color=color, mec="k")
        ax.set(xlim=(0, 8.5), xlabel="W/F$_{t,0}$ [kg s/mol]")
        ax.grid(color="0.9")
        _style_legend(ax, colors)
    axes[0].set(ylabel="conversion [%]", title="Conversions")
    axes[1].set(ylabel="carbon selectivity [%]", title="Selectivities", ylim=(0, 90))
    fig.tight_layout()
    fig.savefig(filename, dpi=110)
    plt.close(fig)


def plot_conditions(sweeps, filename):
    """Conversions and selectivities against temperature (thesis Figure 5.8) and feed CH4/O2 (Figure 5.9)."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.4))
    groups = {"X_CH4": "C0", "X_O2": "C1"}, {"S_C2+": "C2", "S_COx": "C3"}
    titles = {"T": "132 kPa, CH$_4$/O$_2$ = 6, W/F = 2", "CH4/O2": "998 K, 127 kPa, W/F = 2"}
    for row, (key, figure, label, results) in zip(axes, sweeps):
        x = figure[key]
        for ax, colors, kind in zip(row, groups, ("Conversions", "Selectivities")):
            for name, color in colors.items():
                ax.plot(x, [r[True][name] for r in results], "-", color=color)
                ax.plot(x, [r[False][name] for r in results], "--", color=color)
                points = [(xi, yi) for xi, yi in zip(x, figure[name]) if yi is not None]
                ax.plot(*zip(*points), "o", color=color, mec="k")
            ax.set(xlabel=label, ylabel=("conversion" if kind == "Conversions" else "carbon selectivity") + " [%]",
                   title=f"{kind}: {titles[key]}")
            ax.grid(color="0.9")
            if kind == "Conversions":
                _style_legend(ax, colors, loc="upper left")
            else:
                _style_legend(ax, colors, loc="lower left", ncol=3)
        row[1].set_ylim(0, 90)
    fig.tight_layout()
    fig.savefig(filename, dpi=110)
    plt.close(fig)


def main(plot_dir=None):
    gas = gas_phase()
    kinetics = Kinetics(gas)
    print(f"Gas phase: {gas.n_species} species, {gas.n_reactions} reactions")
    for number, (a, _) in FALLOFF.items():
        b, n, E = fit_arrhenius(a)
        T = np.linspace(900.0, 1200.0, 7)
        print(f"   fall-off of reaction {number}: Arrhenius fit within "
              f"{100 * np.max(np.abs(b * T**n * np.exp(-E / (R * T)) / a(T) - 1)):.1f}% over 900-1200 K")

    X_CH4, forward, affinity = rate_check(gas)
    ratio = forward / np.array([row[3] for row in TABLE_3_II])
    print(f"Table 3.II point: CH4 conversion {100 * X_CH4:.1f}% at 41% O2 conversion (table: 12%); "
          f"forward rates {ratio.min():.2f}-{ratio.max():.2f} times the table, median {np.median(ratio):.2f}")

    c = TABLE_4_II
    example = solve_bed(kinetics, c["T"], c["P"], c["CH4/O2"], c["W/F"])
    flat = solve_bed(kinetics, c["T"], c["P"], c["CH4/O2"], c["W/F"], gradients=False)
    for name, result in (("pellet model", example), ("no pellet gradients", flat)):
        p = performance(kinetics, result["C0"], result["outlet"][-1])
        print(f"Table 4.II, {name:19s}: CH4 conversion {p['X_CH4']:.1f}%, O2 conversion {p['X_O2']:.1f}% "
              f"(measured {c['X_CH4']}%, {c['X_O2']}%), C2+ selectivity {p['S_C2+']:.1f}%")
    _, Cc = example["pellet"].split(example["states"][-1])
    print("Pellet center at the outlet [mol/m^3], this model / Table 4.III:")
    print("   " + ", ".join(f"{s} {Cc[0, kinetics.index[s]]:.2g} / {v:.2g}" for s, v in TABLE_4_III.items()))

    f = FIGURE_5_7
    space_time = {g: solve_bed(kinetics, f["T"], f["P"], f["CH4/O2"], 8.0, gradients=g) for g in (True, False)}
    print("Figure 5.7 (973 K, 200 kPa, CH4/O2 = 4), pellet model / measured:")
    for k, w in enumerate(f["W/F"]):
        p = performance(kinetics, space_time[True]["C0"], at(space_time[True], w))
        print(f"   W/F {w:.0f}: " + ", ".join(f"{key} {p[key]:.1f}/{f[key][k]}" for key in
                                            ("X_CH4", "X_O2", "S_C2H6", "S_C2H4", "S_CO", "S_CO2")))

    sweeps = []
    for key, figure, label in (("T", FIGURE_5_8, "temperature [K]"), ("CH4/O2", FIGURE_5_9, "CH$_4$/O$_2$ in the feed")):
        results = []
        for value in figure[key]:
            case = {"T": figure.get("T"), "P": figure["P"], "CH4/O2": figure.get("CH4/O2"), key: value}
            runs = {g: solve_bed(kinetics, case["T"], case["P"], case["CH4/O2"], figure["W/F"], gradients=g)
                    for g in (True, False)}
            results.append({g: performance(kinetics, r["C0"], r["outlet"][-1]) for g, r in runs.items()})
        sweeps.append((key, figure, label, results))
        print(f"Figure {'5.8' if key == 'T' else '5.9'}, pellet model / no pellet gradients / measured:")
        for value, r, *meas in zip(figure[key], results, *(figure[n] for n in ("X_CH4", "X_O2", "S_C2+", "S_COx"))):
            print(f"   {key} {value}: " + ", ".join(f"{n} {r[True][n]:.1f}/{r[False][n]:.1f}/{m}" for n, m in
                                                  zip(("X_CH4", "X_O2", "S_C2+", "S_COx"), meas)))

    print("HO2 at the center of the interstitial gas at the outlet [mol/m^3], this model / Couwenberg et al. (1996) Table 4:")
    diameter = {}
    for d_p, ho2 in TABLE_4_1996.items():
        r = solve_bed(kinetics, c["T"], c["P"], c["CH4/O2"], c["W/F"], d_p=d_p)
        Cg, _ = r["pellet"].split(r["states"][-1])
        diameter[d_p] = (Cg[0, kinetics.index["HO2"]], performance(kinetics, r["C0"], r["outlet"][-1]))
        print(f"   d_p {d_p * 1e3:.2f} mm: {diameter[d_p][0]:.2g} / {ho2:.2g}, C2+ selectivity {diameter[d_p][1]['S_C2+']:.1f}%")

    if plot_dir:
        plot_rate_check(forward, affinity, os.path.join(plot_dir, "oxidative-coupling-of-methane-rate-check.png"))
        plot_profiles(kinetics, example, os.path.join(plot_dir, "oxidative-coupling-of-methane-profiles.png"))
        plot_space_time(kinetics, space_time[True], space_time[False], os.path.join(plot_dir, "oxidative-coupling-of-methane-space-time.png"))
        plot_conditions(sweeps, os.path.join(plot_dir, "oxidative-coupling-of-methane-conditions.png"))
    return example, space_time, sweeps, diameter


if __name__ == "__main__":
    main(plot_dir=os.path.join(os.path.dirname(os.path.abspath(__file__)), "img"))
