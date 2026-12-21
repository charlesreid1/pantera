# Stirred Reactor Blowout Curve

This tutorial computes the steady temperature of a perfectly stirred reactor against residence time, from a lit reactor near equilibrium at long residence times down to blowout, with `StirredReactorNet` and `FuelAir`.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and figure

P. Glarborg, R. J. Kee, J. F. Grcar, and J. A. Miller, "[PSR: A Fortran Program for Modeling Well-Stirred Reactors](https://www.osti.gov/biblio/6143546)," Sandia National Laboratories report SAND86-8209, 1986. PSR is the Chemkin program that solves the steady equations of a perfectly stirred reactor, and the blowout curve is its standard use: the reactor temperature against residence time, which falls as the residence time shortens until the flame blows out.

This page runs stoichiometric methane-air at 1 atm with a 298.15 K inlet and the GRI 3.0 mechanism.

## Perfectly stirred reactor model

A perfectly stirred reactor of volume \(V\) takes fresh gas at mass flow rate \(\dot m\), mixes the gas with its contents at once, and lets gas out at the reactor's own state. PSR solves the steady balances of mass, species \(k\), and energy:

$$
\begin{aligned}
\dot m &= \frac{\rho V}{\tau} \\
\dot m \left(Y_k - Y_{k,\text{in}}\right) &= \dot\omega_k W_k V \\
\dot m \left(h - h_\text{in}\right) &= -\dot Q
\end{aligned}
$$

Here \(\rho\) is the gas density, \(\tau\) the residence time, \(Y_k\) the mass fraction of species \(k\), \(\dot\omega_k\) its molar production rate per unit volume, \(W_k\) its molecular weight, \(h\) the mixture enthalpy per unit mass, and \(\dot Q\) the rate of heat loss, zero for an adiabatic reactor.

`StirredReactorNet` builds the same reactor from Cantera objects and integrates it in time until it stops changing:

- `net.inlet`, a reservoir holding the fresh mixture.
- `net.inlet_mfc`, a mass flow controller feeding the reactor at `reactor.mass / residence_time`, which equals \(\rho V / \tau\).
- `net.reactor`, the stirred reactor.
- `net.outlet_pc`, a pressure controller draining the reactor into `net.exhaust`, a reservoir at the inlet pressure.

```mermaid
flowchart LR
    fresh["pt.FuelAir(CH4, phi=1.0) at 298.15 K"] --> inlet
    lit["same mixture after equilibrate('HP')"] -->|"contents"| reactor
    subgraph net["StirredReactorNet"]
        direction LR
        inlet["net.inlet (Reservoir)"]
        reactor["net.reactor (PanteraReactor)"]
        exhaust["net.exhaust (Reservoir)"]
        inlet -->|"net.inlet_mfc, mass / residence_time"| reactor
        reactor -->|"net.outlet_pc"| exhaust
    end
```

**Figure 1.** Pantera model of the perfectly stirred reactor: the inlet reservoir, mass flow controller, reactor, pressure controller, and exhaust reservoir of a `StirredReactorNet`.

The network integrates `net.reactor` and holds both reservoirs fixed. The [StirredReactorNet](../reactor-networks.md#stirredreactornet) section of the Reactor Networks page describes the class.

## Inlet and starting state

`pt.FuelAir()` builds the inlet mixture. The `mech` argument names the mechanism file, which sets the species, their thermodynamic data, and the reactions; this tutorial uses GRI 3.0, `gri30.yaml`. The reactor starts from the same mixture equilibrated at constant enthalpy and pressure, so the flame starts lit:

```python
import pantera as pt

MECH = "gri30.yaml"
inlet = pt.FuelAir("CH4", phi=1.0, mech=MECH, T=298.15, P=pt.one_atm)
burned = pt.FuelAir("CH4", phi=1.0, mech=MECH, T=298.15, P=pt.one_atm)
burned.equilibrate("HP")      # 2224 K
```

Both gases sit at the inlet pressure. Reactor contents at a different pressure from the inlet start a pressure transient that lasts a few residence times; see [Reactor pressure](../reactor-networks.md#reactor-pressure).

## Steady state at one residence time

`net.advance_to_steady_state()` is Cantera's steady-state integrator. If the integrator fails, the script falls back to 50 residence times of plain time-stepping:

```python
tau = 1.0e-3                  # residence time [s]
net = pt.StirredReactorNet(burned, inlet=inlet, residence_time=tau)
try:
    net.advance_to_steady_state()
except pt.CanteraError:
    net.advance(50 * tau)
print(net.T)                  # 1992 K
```

`net.run()` records the approach to steady state. The run below advances the reactor to 10 residence times and saves 11 states, one residence time apart. With a 1 ms residence time, the reactor falls from the 2224 K equilibrium temperature to 1993 K within one residence time and holds 1992 K from four residence times on:

```python
tau = 1.0e-3                  # residence time [s]
net = pt.StirredReactorNet(burned, inlet=inlet, residence_time=tau)
states = net.run(10 * tau, n_points=11)
for t, T in zip(states.t, states.T):
    print(f"{t * 1e3:4.0f} ms  {T:7.1f} K")
```

Cantera reactors share their gas object with the caller and change the gas's state as they integrate. The script passes each reactor a copy of the starting gas, made with `copy_gas()`, so one reactor's run does not change the next reactor's starting state.

## Residence-time sweep

The sweep steps the residence time down on a log scale from 0.1 s to 10 µs. Each reactor starts from the previous reactor's steady state, so the sweep stays on the burning branch, and the sweep stops at the first reactor that blows out:

```python
def sweep(residence_times, inlet, start):
    contents = start
    results = []
    for tau in sorted(residence_times, reverse=True):
        net = steady_state(contents, inlet, tau)
        results.append((tau, net.T, copy_gas(net.reactor.phase)))
        if not is_lit(net.T):
            break
        contents = results[-1][2]
    return results
```

## Blowout point

A reactor counts as lit when its steady temperature is more than 300 K above the inlet temperature. Bisection on a log scale, between the last lit residence time and the first blown-out residence time, narrows the blowout point until the two residence times differ by 1%. Each trial reactor starts from the steady state of the last lit reactor:

```python
while tau_lit / tau_out > 1.01:
    tau = np.sqrt(tau_lit * tau_out)
    net = steady_state(gas_lit, inlet, tau)
    if is_lit(net.T):
        tau_lit, gas_lit = tau, copy_gas(net.reactor.phase)
    else:
        tau_out = tau
```

## Results

The full script below runs 17 residence times and the bisection in about 6 s, prints the steady temperatures, and saves the plot below to `stirred_reactor_blowout.png`:

- **0.1 s:** 2207 K
- **10 ms:** 2136 K
- **1 ms:** 1992 K
- **316 µs:** 1898 K
- **178 µs:** 1844 K
- **100 µs:** 1776 K
- **56 µs:** 298 K, blown out

The bisection puts blowout at a residence time of 80 µs, where the last lit reactor holds 1718 K, about 500 K below the adiabatic flame temperature.

![Steady reactor temperature against residence time for stoichiometric methane-air at 1 atm with a 298 K inlet. The temperature falls from 2207 K at 0.1 s to 1718 K at the 80 µs blowout point, and the reactor at 56 µs sits at the 298 K inlet temperature.](img/stirred-reactor-blowout.png)

**Figure 2.** Steady reactor temperature against residence time for stoichiometric methane-air at 1 atm, down to blowout.

The `plot()` function in the script draws the burning branch on a log residence-time axis, marks the blowout residence time with a dashed line, and shows the blown-out reactor as an open circle:

```python
ax.plot(*zip(*sorted(lit)), color=color, lw=2, marker="o", ms=5,
        label="burning branch")
ax.plot(*zip(*out), ls="none", marker="o", ms=6, mfc="none", mec=color,
        label="blown out")
ax.axvline(tau_b, color="gray", ls="--", lw=1)
ax.set_xscale("log")
```

## Limits

Pantera reaches each steady state by stepping the reactor forward in time, so the sweep finds the stable burning branch and the blowout point. The full blowout curve is S-shaped: below the burning branch, an unstable middle branch joins the blowout point to the cold, unburned branch. A time-stepping reactor never settles on the unstable branch. PSR solves the steady equations with Newton's method, and tracing the middle branch takes arc-length continuation, which Pantera does not have.

## Full script

The script lives at `docs/tutorials/stirred_reactor_blowout.py` in the Pantera repository. Run `python stirred_reactor_blowout.py` to print the table and save the plot.

```python
--8<-- "docs/tutorials/stirred_reactor_blowout.py"
```
