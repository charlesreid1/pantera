"""
Rapid compression machine: stoichiometric hydrogen compressed to 30 bar,
with heat loss through an effective volume, after Mittal and Sung (2007),
Fig. 18. Also runs the same ignition with a heat-transfer wall in place of
the effective volume after top dead center.
"""

import numpy as np

import pantera as pt

MECH = "SanDiego.yaml"
SPECIES = ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2", "AR"]
MIXTURE = "H2:2, O2:1, N2:2.9, AR:10.1"
T0 = 298.0  # initial temperature [K]
TORR = pt.one_atm / 760.0
# Initial pressure [Torr] and compressed temperature Tc [K] of the two runs in Fig. 18
RUNS = {640.0: 1010.5, 705.8: 977.0}

# Fig. 18 readings, time [ms] after top dead center (TDC) and pressure [bar].
# Compression stroke, the same for both runs:
COMPRESSION = [
    (-15.0, 2.19), (-14.0, 2.36), (-13.0, 2.66), (-12.0, 2.96), (-11.0, 3.33),
    (-10.0, 3.77), (-9.0, 4.38), (-8.0, 5.12), (-7.0, 6.09), (-6.0, 7.41),
    (-5.5, 8.25), (-5.0, 9.33), (-4.5, 10.57), (-4.0, 12.12), (-3.5, 14.04),
    (-3.0, 16.40), (-2.5, 18.89), (-2.0, 21.78), (-1.5, 25.08), (-1.0, 27.41),
    (-0.5, 29.19), (0.0, 29.80),
]
# Non-reactive runs after TDC, the mean of the two non-reactive curves:
NON_REACTIVE = [
    (0.0, 29.80), (1.0, 29.70), (2.0, 29.43), (3.0, 29.23), (5.0, 28.59),
    (8.0, 27.85), (12.0, 27.14), (15.0, 26.62), (18.0, 26.25), (20.0, 26.05),
    (22.0, 25.85),
]
# Ignition time [ms] after TDC, keyed by initial pressure [Torr]
FIGURE_18 = {
    640.0: {"Experiment": 4.3, "O'Conaire et al. 2004": 4.3,
            "Li et al. 2004": 5.2, "Davis et al. 2005": 5.7},
    705.8: {"Experiment": 13.8, "O'Conaire et al. 2004": 14.9,
            "Li et al. 2004": 18.9, "Davis et al. 2005": 22.0},
}

# Reactor geometry: 2-inch bore, 10-inch stroke
BORE = 2.0 * 0.0254
STROKE = 10.0 * 0.0254
AREA = np.pi * BORE**2 / 4


def mechanism():
    return pt.subset_mechanism(MECH, SPECIES)


def initial_state(gas, P0_torr):
    gas.TPX = T0, P0_torr * TORR, MIXTURE
    return gas


def isentropic_volume_ratio(gas, P0_torr, P_bar):
    """V(P) / V0 for an isentropic compression from (T0, P0) to pressure P."""
    initial_state(gas, P0_torr)
    s0, v0 = gas.s, gas.v
    gas.SP = s0, P_bar * 1e5
    ratio = gas.v / v0
    initial_state(gas, P0_torr)
    return ratio


def core_temperature(gas, P0_torr, Pc_bar):
    """Adiabatic core temperature Tc [K] at TDC from the pressure at TDC."""
    initial_state(gas, P0_torr)
    gas.SP = gas.s, Pc_bar * 1e5
    Tc = gas.T
    initial_state(gas, P0_torr)
    return Tc


def effective_volume(gas, P0_torr):
    """
    Effective volume [m^3] against time after TDC [s], from the Fig. 18 readings:
    the volume an isentropic core needs to follow the compression stroke and then
    the non-reactive pressure decay.
    """
    t_ms, P_bar = zip(*(COMPRESSION + NON_REACTIVE[1:]))
    ratio = [isentropic_volume_ratio(gas, P0_torr, P) for P in P_bar]
    V_tdc = STROKE * AREA / (1.0 / ratio[len(COMPRESSION) - 1] - 1.0)
    V_bdc = V_tdc / ratio[len(COMPRESSION) - 1]
    t = np.array(t_ms) * 1e-3
    lnV = np.log(V_bdc * np.array(ratio))
    slope = (lnV[-1] - lnV[-2]) / (t[-1] - t[-2])

    def volume(t_after_tdc):
        if t_after_tdc > t[-1]:
            return float(np.exp(lnV[-1] + slope * (t_after_tdc - t[-1])))
        return float(np.exp(np.interp(t_after_tdc, t, lnV)))

    return volume


def pressure_trace(gas, P0_torr, reactive=True, heat_loss=None, t_end=0.03):
    """
    Compress the mixture from the first Fig. 18 reading to TDC and on to t_end
    after TDC. Return times after TDC [s] and pressures [Pa].

    With heat_loss=dict(h=..., T_wall=...), the volume stays at its TDC value after
    TDC and a wall with heat transfer coefficient h [W/m^2/K] cools the gas instead.
    """
    V_eff = effective_volume(gas, P0_torr)
    t_start = COMPRESSION[0][0] * 1e-3
    if heat_loss is None:
        volume = lambda t: V_eff(t + t_start)
    else:
        volume = lambda t: V_eff(min(t + t_start, 0.0))
    # Start at the first reading, on the isentrope through (T0, P0)
    initial_state(gas, P0_torr)
    gas.SP = gas.s, COMPRESSION[0][1] * 1e5
    gas.set_multiplier(1.0 if reactive else 0.0)

    kwargs = {}
    if heat_loss is not None:
        V_tdc = V_eff(0.0)
        wall_area = 2 * AREA + np.pi * BORE * V_tdc / AREA  # chamber surface at TDC
        kwargs["heat_loss"] = dict(h=0.0, area=wall_area, T_wall=heat_loss["T_wall"])
    pc = pt.CompressionPC(gas, volume=volume, **kwargs)
    net = pt.PanteraReactorNet([pc])
    net.atol = 1e-18
    net.max_time_step = 1e-4  # keeps the trace smooth and the last step near t_end

    times, pressures = [], []
    Pc = COMPRESSION[-1][1] * 1e5

    def record(r):
        times.append(net.time + t_start)
        pressures.append(r.P)
        return r.P > 2.0 * Pc  # ignited

    if heat_loss is not None:
        # The effective volume holds the heat loss up to TDC; the wall takes over after TDC
        net.advance_until(record, -t_start)
        pc.heat_loss_wall.heat_transfer_coeff = heat_loss["h"]
    net.advance_until(record, t_end - t_start)
    gas.set_multiplier(1.0)
    return np.array(times), np.array(pressures)


def ignition_delay(times, pressures):
    """Time of peak dP/dt after TDC [s], or None if the pressure never doubles."""
    if pressures.max() < 2.0 * COMPRESSION[-1][1] * 1e5:
        return None
    after = times > 1e-4
    dPdt = np.gradient(pressures, times)
    return times[after][np.argmax(dPdt[after])]


def fit_heat_transfer(gas, P0_torr, T_wall=T0):
    """Heat transfer coefficient [W/m^2/K] that matches the last non-reactive reading."""
    t_fit, P_fit = NON_REACTIVE[-1][0] * 1e-3, NON_REACTIVE[-1][1] * 1e5
    lo, hi = 0.0, 500.0
    while hi - lo > 0.5:
        h = 0.5 * (lo + hi)
        t, P = pressure_trace(gas, P0_torr, reactive=False,
                              heat_loss=dict(h=h, T_wall=T_wall), t_end=t_fit)
        lo, hi = (h, hi) if P[-1] > P_fit else (lo, h)
    return 0.5 * (lo + hi)


def plot(traces, filename):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 5))
    colors = {640.0: "#257de0", 705.8: "#f47230"}
    for P0, color in colors.items():
        t, P = traces[P0, "reactive"]
        ax.plot(t * 1e3, P / 1e5, color=color, lw=2, label=f"P0 = {P0} Torr")
        t, P = traces[P0, "heat loss"]
        ax.plot(t * 1e3, P / 1e5, color=color, lw=1, ls="--")
        t, P = traces[P0, "non-reactive"]
        ax.plot(t * 1e3, P / 1e5, color="0.4", lw=1)
        tau = FIGURE_18[P0]["Experiment"]
        ax.plot([tau, tau], [30, 50], color=color, lw=1, ls=":")
    t, P = zip(*(COMPRESSION + NON_REACTIVE[1:]))
    ax.plot(t, P, ls="none", marker="o", ms=4, mfc="none", mec="0.15",
            label="paper, Fig. 18 readings")
    ax.plot([], [], color="0.15", lw=1, ls="--", label="heat-transfer wall")
    ax.plot([], [], color="0.15", lw=1, ls=":", label="paper, Fig. 18 ignition")
    ax.set(xlim=(-15, 23), ylim=(0, 50), xlabel="Time after TDC [ms]",
           ylabel="Pressure [bar]", title="H2/O2/N2/Ar = 2/1/2.9/10.1, T0 = 298 K")
    ax.grid(color="0.9")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(plot_file=None, runs=RUNS):
    gas = mechanism()
    print(f"Mechanism: {gas.n_species} species, {gas.n_reactions} reactions")

    print("Adiabatic core at TDC, Pc = 29.8 bar")
    print("P0 [Torr]  Paper Tc [K]  Pantera Tc [K]  Effective CR")
    for P0, Tc_paper in runs.items():
        Tc = core_temperature(gas, P0, COMPRESSION[-1][1])
        cr = 1.0 / isentropic_volume_ratio(gas, P0, COMPRESSION[-1][1])
        print(f"{P0:9.1f}  {Tc_paper:12.1f}  {Tc:14.1f}  {cr:12.2f}")

    traces, delays = {}, {}
    for P0 in runs:
        h = fit_heat_transfer(gas, P0)
        traces[P0, "non-reactive"] = pressure_trace(gas, P0, reactive=False, t_end=0.023)
        traces[P0, "reactive"] = pressure_trace(gas, P0)
        traces[P0, "heat loss"] = pressure_trace(gas, P0, heat_loss=dict(h=h, T_wall=T0))
        delays[P0] = {
            "effective volume": ignition_delay(*traces[P0, "reactive"]),
            "heat-transfer wall": ignition_delay(*traces[P0, "heat loss"]),
            "h": h,
        }

    print("Ignition delay after TDC [ms]")
    for P0, d in delays.items():
        print(f"P0 = {P0} Torr")
        for name, tau in FIGURE_18[P0].items():
            print(f"  {name:26s} {tau:5.1f}")
        print(f"  {'Pantera, effective volume':26s} {d['effective volume'] * 1e3:5.1f}")
        print(f"  {'Pantera, heat-transfer wall':26s} {d['heat-transfer wall'] * 1e3:5.1f}"
              f"  (h = {d['h']:.0f} W/m^2/K)")

    if plot_file:
        plot(traces, plot_file)
    return delays


if __name__ == "__main__":
    main(plot_file="rapid_compression_machine.png")
