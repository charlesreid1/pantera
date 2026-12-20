"""
Stirred reactor blowout curve: steady reactor temperature against
residence time for stoichiometric methane-air, down to blowout.
"""

import numpy as np

import pantera as pt

# Mechanism file: species, thermo data, and reactions
MECH = "gri30.yaml"
FUEL = "CH4"
PHI = 1.0
# Inlet temperature [K]
T_INLET = 298.15
# Pressure [Pa]
P = pt.one_atm
# Temperature rise above the inlet [K] that counts as lit
LIT_MARGIN = 300.0


def copy_gas(gas):
    """A new Solution with the same mechanism and state as ``gas``."""
    new = pt.Solution(gas.source)
    new.TPY = gas.TPY
    return new


def inlet_gas():
    """Fresh fuel-air mixture fed to the reactor."""
    return pt.FuelAir(FUEL, phi=PHI, mech=MECH, T=T_INLET, P=P)


def burned_gas():
    """The inlet mixture at equilibrium at constant enthalpy and pressure."""
    g = inlet_gas()
    g.equilibrate("HP")
    return g


def steady_state(contents, inlet, residence_time):
    """Run a stirred reactor from ``contents`` to steady state and return the network."""
    net = pt.StirredReactorNet(
        copy_gas(contents), inlet=inlet, residence_time=residence_time
    )
    try:
        net.advance_to_steady_state()
    except pt.CanteraError:
        net.advance(50 * residence_time)
    return net


def is_lit(T):
    return T > T_INLET + LIT_MARGIN


def sweep(residence_times, inlet=None, start=None):
    """
    Steady reactor temperature at each residence time, from longest to
    shortest, starting each reactor from the previous steady state.
    Stops at the first blown-out reactor. Returns a list of
    ``(residence_time, T, steady_gas)``.
    """
    inlet = inlet_gas() if inlet is None else inlet
    contents = burned_gas() if start is None else start
    results = []
    for tau in sorted(residence_times, reverse=True):
        net = steady_state(contents, inlet, tau)
        results.append((tau, net.T, copy_gas(net.reactor.phase)))
        if not is_lit(net.T):
            break
        contents = results[-1][2]
    return results


def blowout(tau_lit, gas_lit, tau_out, inlet=None, rtol=0.01):
    """
    Bisect on a log scale between a lit residence time ``tau_lit`` (with
    its steady gas ``gas_lit``) and a blown-out residence time ``tau_out``
    until the two differ by ``rtol``. Returns the last lit residence time
    and its steady temperature.
    """
    inlet = inlet_gas() if inlet is None else inlet
    T_lit = gas_lit.T
    while tau_lit / tau_out > 1.0 + rtol:
        tau = np.sqrt(tau_lit * tau_out)
        net = steady_state(gas_lit, inlet, tau)
        if is_lit(net.T):
            tau_lit, T_lit, gas_lit = tau, net.T, copy_gas(net.reactor.phase)
        else:
            tau_out = tau
    return tau_lit, T_lit


def plot(results, tau_b, T_b, filename):
    """Plot steady temperature against residence time and save it to ``filename``."""
    import matplotlib.pyplot as plt

    lit = [(tau, T) for tau, T, _ in results if is_lit(T)] + [(tau_b, T_b)]
    out = [(tau, T) for tau, T, _ in results if not is_lit(T)]
    color = "#d9480f"

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(
        *zip(*sorted(lit)), color=color, lw=2, marker="o", ms=5, label="burning branch"
    )
    ax.plot(
        *zip(*out),
        ls="none",
        marker="o",
        ms=6,
        mfc="none",
        mec=color,
        label="blown out",
    )
    ax.axvline(tau_b, color="gray", ls="--", lw=1)
    ax.annotate(
        f"blowout\n{tau_b * 1e6:.0f} µs",
        (tau_b, 900),
        xytext=(8, 0),
        textcoords="offset points",
        va="center",
        color="0.25",
    )
    ax.set_xscale("log")
    ax.set_xlabel("Residence time [s]")
    ax.set_ylabel("Steady reactor temperature [K]")
    ax.set_title("Stoichiometric methane-air stirred reactor, 1 atm, 298 K inlet")
    ax.grid(True, which="major", color="0.9")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)
    plt.close(fig)


def main(n_points=17, tau_max=0.1, tau_min=1.0e-5, plot_file=None):
    residence_times = np.logspace(np.log10(tau_max), np.log10(tau_min), n_points)
    inlet = inlet_gas()
    results = sweep(residence_times, inlet=inlet)

    print(f"{'residence time [s]':>18}  {'T [K]':>7}")
    for tau, T, _ in results:
        print(f"{tau:18.3e}  {T:7.1f}")

    (tau_lit, _, gas_lit), (tau_out, T_out, _) = results[-2], results[-1]
    if is_lit(T_out):
        print("The reactor stayed lit down to the shortest residence time.")
        return results, None
    tau_b, T_b = blowout(tau_lit, gas_lit, tau_out, inlet=inlet)
    print(f"Blowout residence time: {tau_b:.3e} s, last lit temperature {T_b:.1f} K")

    if plot_file is not None:
        plot(results, tau_b, T_b, plot_file)
        print(f"Saved the plot to {plot_file}")
    return results, tau_b


if __name__ == "__main__":
    main(plot_file="stirred_reactor_blowout.png")
