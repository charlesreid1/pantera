"""
HCCI engine: natural gas in a Volvo TD100 cylinder at 2 bar boost, single zone
against 10 zones, after Aceves et al. (2000), Fig. 6 and Table 2. The zones are
a PanteraReactorNet subclass of CompressionPC reactors at one shared pressure.
"""

import cantera as ct
import numpy as np

import pantera as pt

MECH = "gri30.yaml"
# Natural gas, the paper's Table 1, volume %; n-butane (1.4%) lumped into propane by carbon
FUEL = "CH4:91.1, C2H6:4.7, C3H8:3.57, N2:0.6, CO2:0.5"
AIR = "O2:0.21, N2:0.79"
PHI = 0.259

# Volvo TD100, the paper's Table 1
BORE = 0.12065  # m
STROKE = 0.140  # m
ROD = 0.260  # m
CR = 21.0  # geometric compression ratio
RPM = 1000.0
THETA_IVC = -167.0  # intake valve closing, 13 deg after bottom dead center
THETA_EVO = 141.0  # exhaust valve opening, 39 deg before bottom dead center
PISTON_AREA = np.pi * BORE**2 / 4
V_DISP = PISTON_AREA * STROKE
V_CLEAR = V_DISP / (CR - 1)
T_WALL = 454.0  # K, the paper's head, piston, and liner temperatures weighted by area at TDC

# Zones, the paper's Step 3 and Fig. 2: mass fraction and temperature [K] at 5 deg before TDC, coldest first
THETA_SPLIT = -5.0
ZONE_MASS = [0.01, 0.01, 0.01, 0.01, 0.01, 0.02, 0.06, 0.17, 0.30, 0.40]
ZONE_T = [636.2, 751.3, 907.9, 928.3, 945.4, 967.1, 991.4, 1019.1, 1041.4, 1060.5]
# Zones 1-7 sit in the crevice and boundary layer (the paper's Fig. 3) and share the wall heat loss by mass
ZONE_WALL = [1, 1, 1, 1, 1, 1, 1, 0, 0, 0]

# Fig. 6 readings, 2 bar boost experiment: crank angle [deg] and pressure [bar]
FIGURE_6 = [
    (-30, 52.8), (-25, 68.3), (-20, 88.5), (-15, 113.2), (-10, 139.1), (-6, 156.6),
    (-5, 159.3), (-3, 166.9), (-2, 173.1), (-1, 180.2), (0, 195.0), (1, 209.8),
    (2, 243.6), (3, 247.5), (4, 253.7), (5, 253.2), (10, 223.1), (20, 143.5), (25, 110.9),
]
# Table 2, 2 bar boost
TABLE_2 = {"peak pressure [bar]": 251.0, "peak heat release [deg]": 3.0,
           "10-90% burn duration [deg]": 5.3, "combustion efficiency [%]": 92.0}


def cylinder_volume(theta):
    """Slider-crank cylinder volume [m^3] at crank angle theta [deg], 0 at top dead center (TDC)."""
    a = STROKE / 2
    th = np.radians(theta)
    s = a * np.cos(th) + np.sqrt(ROD**2 - (a * np.sin(th)) ** 2)
    return V_CLEAR + PISTON_AREA * (ROD + a - s)


def wall_area(theta):
    """Cylinder head, piston crown, and exposed liner [m^2]."""
    return 2 * PISTON_AREA + np.pi * BORE * (cylinder_volume(theta) - V_CLEAR) / PISTON_AREA


def seconds(degrees):
    """Time [s] for the crank to turn `degrees`."""
    return degrees / (6.0 * RPM)


def charge(T, P):
    gas = pt.Solution(MECH)
    gas.TP = T, P
    gas.set_equivalence_ratio(PHI, FUEL, AIR)
    return gas


class Woschni:
    """Woschni's heat transfer coefficient [W/m^2/K], with the motored pressure taken from intake valve closing."""

    def __init__(self, gas):
        self.P_ref, self.T_ref, self.V_ref = gas.P, gas.T, cylinder_volume(THETA_IVC)
        self.gamma = gas.cp / gas.cv
        self.piston_speed = 2 * STROKE * RPM / 60.0

    def __call__(self, theta, P, T):
        V = cylinder_volume(theta)
        P_motored = self.P_ref * (self.V_ref / V) ** self.gamma
        C2 = 3.24e-3 if theta > THETA_SPLIT else 0.0  # combustion term
        w = 2.28 * self.piston_speed + C2 * V_DISP * self.T_ref / (self.P_ref * self.V_ref) * max(P - P_motored, 0.0)
        return 3.26 * BORE**-0.2 * (P / 1e3) ** 0.8 * T**-0.55 * w**0.8


class MultiZoneEngine(pt.PanteraReactorNet):
    """
    Cylinder split into zones of one shared pressure, starting at crank angle theta0.
    Each zone is a CompressionPC whose piston sweeps the zone's share of the cylinder
    volume; walls with expansion coefficient K tie every zone to the last zone, so
    the zones trade volume until their pressures match. Each zone loses heat to the
    wall through its share of Woschni's conductance h A.
    """

    def __init__(self, zones, wall_shares, theta0, woschni, K=1e-4):
        self.theta0, self.woschni, self.heat_share = theta0, woschni, wall_shares
        # Zone volumes at theta0: mass times specific volume, scaled to fill the cylinder
        volumes = np.array([m * g.v for m, g in zones])
        fractions = volumes / volumes.sum()
        self.zones = [
            pt.CompressionPC(
                g,
                volume=lambda t, f=f: f * cylinder_volume(self.crank_angle(t)),
                heat_loss=dict(h=0.0, area=1.0, T_wall=T_WALL),
            )
            for (m, g), f in zip(zones, fractions)
        ]
        self.ties = [ct.Wall(self.zones[-1], z, A=1.0, K=K) for z in self.zones[:-1]]
        super().__init__(self.zones)
        self.atol = 1e-12
        self.max_time_step = seconds(0.5)

    def crank_angle(self, t=None):
        return self.theta0 + 6.0 * RPM * (self.time if t is None else t)

    def mean_temperature(self):
        return sum(z.mass * z.T for z in self.zones) / sum(z.mass for z in self.zones)

    def update_heat_loss(self):
        theta = self.crank_angle()
        hA = self.woschni(theta, self.zones[0].P, self.mean_temperature()) * wall_area(theta)
        for z, share in zip(self.zones, self.heat_share):
            z.heat_loss_wall.heat_transfer_coeff = share * hA

    def heat_release_rate(self):
        """Chemical heat release rate [W] summed over the zones."""
        return sum(
            -np.dot(z.phase.partial_molar_enthalpies, z.phase.net_production_rates) * z.volume
            for z in self.zones
        )


def run(zones, wall_shares, theta0, theta_end, woschni):
    """Run the zones from theta0 to theta_end. Return crank angle, pressure [Pa], mean T [K], heat release rate [W]."""
    net = MultiZoneEngine(zones, wall_shares, theta0, woschni)
    rows = []

    def record(z):
        net.update_heat_loss()
        rows.append((net.crank_angle(), z.P, net.mean_temperature(), net.heat_release_rate()))
        return False

    net.update_heat_loss()
    net.advance_until(record, seconds(theta_end - theta0))
    return np.array(rows), net


def compression(T_ivc, P_ivc):
    """Single zone from intake valve closing to the zone split. Return the gas at the split, the trace, and Woschni."""
    gas = charge(T_ivc, P_ivc)
    woschni = Woschni(gas)
    rows, net = run([(1.0, gas)], [1.0], THETA_IVC, THETA_SPLIT, woschni)
    return net.zones[0].phase, rows, woschni


def calibrate(iterations=6):
    """
    The paper's Step 7: adjust the temperature and pressure at intake valve closing so
    the compressed charge at the split matches the zones' mean temperature (Fig. 2) and
    the measured pressure (Fig. 6).
    """
    T_target = float(np.dot(ZONE_MASS, ZONE_T))
    P_target = dict(FIGURE_6)[THETA_SPLIT] * 1e5
    T_ivc, P_ivc = 400.0, 3.0e5
    for _ in range(iterations):
        gas, _, _ = compression(T_ivc, P_ivc)
        T_ivc *= T_target / gas.T
        P_ivc *= P_target / gas.P
    return T_ivc, P_ivc


def zones_at_split(gas):
    """The paper's 10 zones: the split state's pressure and composition at each zone temperature."""
    zones = []
    for m, T in zip(ZONE_MASS, ZONE_T):
        g = pt.Solution(MECH)
        g.TPY = T, gas.P, gas.Y
        zones.append((m, g))
    return zones


def chemical_enthalpy(phase, mass):
    """Enthalpy [J] the gas would release burning to CO2 and H2O, both taken at 298 K."""
    g = pt.Solution(MECH)
    g.TPY = 298.15, ct.one_atm, phase.Y
    h = g.enthalpy_mass
    n = {e: g.elemental_mole_fraction(e) for e in ("C", "H", "O", "N")}
    g.TPX = 298.15, ct.one_atm, {"CO2": n["C"], "H2O": n["H"] / 2, "N2": n["N"] / 2,
                                 "O2": n["O"] / 2 - n["C"] - n["H"] / 4}
    return mass * (h - g.enthalpy_mass)


def results(rows, net, gas):
    """Peak pressure, crank angle of peak heat release, 10-90% burn duration, combustion efficiency."""
    theta, P, q = rows[:, 0], rows[:, 1], rows[:, 3]
    Q = np.concatenate([[0.0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(seconds(theta)))])
    Q10, Q90 = np.interp([0.1, 0.9], Q / Q[-1], theta)
    left = sum(chemical_enthalpy(z.phase, z.mass) for z in net.zones)
    total = chemical_enthalpy(gas, sum(z.mass for z in net.zones))
    return {"peak pressure [bar]": P.max() / 1e5, "peak heat release [deg]": theta[np.argmax(q)],
            "10-90% burn duration [deg]": Q90 - Q10, "combustion efficiency [%]": 100 * (1 - left / total)}


def plot(single, multi, filename):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 5))
    x, y = zip(*FIGURE_6)
    ax.plot(x, y, ls="none", marker="o", ms=5, mfc="none", mec="0.15", label="paper, Fig. 6 experiment")
    ax.plot(single[:, 0], single[:, 1] / 1e5, color="#257de0", lw=1.5, ls=":", label="single zone")
    ax.plot(multi[:, 0], multi[:, 1] / 1e5, color="#f47230", lw=2, label="10 zones")
    ax.set(xlim=(-30, 30), ylim=(0, 300), xlabel="Crank angle [deg]", ylabel="Pressure [bar]",
           title="Volvo TD100, natural gas, 2 bar boost")
    ax.grid(color="0.9")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(plot_file=None):
    T_ivc, P_ivc = calibrate()
    gas, before, woschni = compression(T_ivc, P_ivc)
    print(f"Intake valve closing: {T_ivc:.1f} K, {P_ivc / 1e5:.3f} bar")
    print(f"At {THETA_SPLIT:.0f} deg: {gas.T:.1f} K, {gas.P / 1e5:.1f} bar")

    one = pt.Solution(MECH)
    one.TPY = gas.TPY
    single, single_net = run([(1.0, one)], [1.0], THETA_SPLIT, THETA_EVO, woschni)
    multi, multi_net = run(zones_at_split(gas), [w * m for w, m in zip(ZONE_WALL, ZONE_MASS)],
                           THETA_SPLIT, THETA_EVO, woschni)
    single = np.vstack([before, single])
    multi = np.vstack([before, multi])

    r1, r10 = results(single, single_net, gas), results(multi, multi_net, gas)
    print(f"{'':28s} {'Paper':>8s} {'1 zone':>8s} {'10 zones':>8s}")
    for key, paper in TABLE_2.items():
        print(f"{key:28s} {paper:8.1f} {r1[key]:8.1f} {r10[key]:8.1f}")

    print("Zones at exhaust valve opening")
    print("zone  mass [%]  T [K]   CH4       CO        NO")
    for i, (m, z) in enumerate(zip(ZONE_MASS, multi_net.zones)):
        X = [z.phase[s].X[0] for s in ("CH4", "CO", "NO")]
        print(f"{i + 1:4d}  {100 * m:8.0f}  {z.T:5.0f}  {X[0]:8.1e}  {X[1]:8.1e}  {X[2]:8.1e}")

    if plot_file:
        plot(single, multi, plot_file)
    return r1, r10, multi_net


if __name__ == "__main__":
    main(plot_file="hcci_engine.png")
