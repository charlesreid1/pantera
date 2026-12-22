# Rapid Compression Machine

This tutorial rebuilds the hydrogen ignition runs of Figure 18 of Mittal and Sung (2007): a stoichiometric hydrogen mixture compressed to 30 bar in a rapid compression machine, with heat loss modeled through an effective volume. It then reruns the same ignition with a heat-transfer wall in place of the effective volume and shows why the two heat-loss models give different ignition delays from the same pressure trace.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and figure

G. Mittal and C.-J. Sung, "[A rapid compression machine for chemical kinetics studies at elevated pressures and temperatures](https://doi.org/10.1080/00102200600671898)," Combustion Science and Technology 179:497-530, 2007.

A rapid compression machine (RCM) drives a piston through a single stroke in 20 to 40 ms, compressing a premixed charge to high pressure and temperature. The piston then stays locked at top dead center (TDC), the end of the stroke, and a pressure transducer records the charge until it ignites. The paper's machine has a 2-inch reactor bore and a stroke of 7 to 10 inches, with compression ratios up to 21. A crevice machined into the side of the piston swallows the cold boundary layer that the piston scrapes off the cylinder wall, so the gas in the middle of the chamber stays at one temperature.

Figure 18 of the paper plots pressure against time for a stoichiometric hydrogen mixture, H2/O2/N2/Ar = 2/1/2.9/10.1 by mole, starting at \(T_0 = 298\) K. Time zero is TDC. The figure shows two runs:

- **Run at 640 Torr:** initial pressure \(P_0 = 640\) Torr, compressed temperature \(T_c = 1010.5\) K.
- **Run at 705.8 Torr:** \(P_0 = 705.8\) Torr, \(T_c = 977\) K.

Both runs reach about 30 bar at TDC. For each run the figure shows the measured pressure, the measured pressure of a non-reactive mixture with the same heat capacity, and predictions from three hydrogen mechanisms: Li et al. (2004), O'Conaire et al. (2004), and Davis et al. (2005).

## Pantera model

The paper ran its simulations in SENKIN, a Sandia program for a uniform gas whose volume follows a given function of time. In Pantera the same model is one reactor in one network. Cantera holds the chemistry and integrates the reactor in time, with CVODES, the stiff ODE solver from the SUNDIALS library. Pantera trims the mechanism and supplies the piston-cylinder reactor whose volume follows a function of time. The tutorial script, in plain Python, turns the paper's Fig. 18 readings into that volume function, fits the heat-transfer coefficient, and reads the ignition delay off the pressure trace.

```mermaid
flowchart TB
    subgraph setup["tutorial script, setup: Python"]
        direction TB
        veff["effective_volume(): V_eff(t) from the Fig. 18 readings"]
        trace["pressure_trace(): builds the reactor and the network"]
    end
    subgraph pantera["Pantera"]
        direction TB
        subset["subset_mechanism(): San Diego mechanism, H2-O2 species, N2, Ar"]
        pc["CompressionPC: piston wall driven by V_eff(t), optional heat-loss wall"]
        net["PanteraReactorNet.advance_until(): steps and records"]
    end
    subgraph cantera["Cantera"]
        direction TB
        gas["Solution: thermodynamics and kinetics"]
        objects["Reactor, Wall, and Reservoir objects"]
        cvodes["ReactorNet: CVODES integrates the reactor"]
    end
    subgraph analysis["tutorial script, analysis: Python"]
        direction TB
        delay["ignition_delay(): time of the peak dP/dt"]
        fit["fit_heat_transfer(): bisection on h against the non-reactive trace"]
    end
    veff --> pc
    trace --> pc
    trace --> net
    subset --> gas
    gas --> objects
    pc --> objects
    objects --> cvodes
    net --> cvodes
    cvodes -->|"pressure trace"| delay
    cvodes -->|"pressure trace"| fit
```

**Figure 1.** Division of labor in the rapid compression machine model: the tutorial script writes the volume function and analyzes the pressure trace, Pantera supplies the trimmed mechanism, the piston-cylinder reactor, and the stepping, and Cantera supplies the chemistry and the time integration. The heat-transfer fit runs one non-reactive trace per guess of h.

- **`pc`, the reactor:** a `CompressionPC`, one of the [piston-cylinder reactors](../reactors.md#piston-cylinder-reactors). The reactor holds the gas as one uniform core, the paper's adiabatic core, and the network integrates its mass, volume, energy, and species.
- **`pc.w`, the piston:** a Cantera `Wall` between the reactor and the environment reservoir `pc.env`. `CompressionPC` sets the wall's velocity from the volume function, so the piston follows \(V_{\mathrm{eff}}(t)\) and the environment's pressure never moves the piston. The reservoir only gives the piston a second side.
- **`pc.heat_loss_wall`, the heat-loss wall:** the `heat_loss=` argument adds a second `Wall`, with heat transfer coefficient \(h\) and area `wall_area`, to a reservoir at the wall temperature, as on the [Heat loss](../reactors.md#heat-loss) section of the Reactors page. Only the heat-transfer wall runs carry this wall.
- **`net`, the network:** a [`PanteraReactorNet`](../reactor-networks.md#panterareactornet) holding the one reactor. The reservoirs keep their state for the whole run, and `net.advance_until()` steps the network and records the trace.

`CompressionPC` inherits from the reactor classes on the Reactors page:

```mermaid
classDiagram
    direction TB
    Reactor <|-- PanteraReactor
    PanteraReactor <|-- PistonCylinder
    PistonCylinder <|-- CompressionPC
    class Reactor {
        <<cantera>>
    }
    class PanteraReactor {
        P, X
        add_heat_loss(h, area, T_wall)
    }
    class PistonCylinder {
        w : Wall
        env : Reservoir
    }
    class CompressionPC {
        volume_function(t)
    }
```

**Figure 2.** Class chain of `CompressionPC`, from Cantera's `Reactor`.

## Adiabatic core

Heat flows from the hot gas into the cold cylinder wall during and after compression, so the gas is not compressed adiabatically. The paper follows the adiabatic core hypothesis: a thin layer of gas next to the wall cools, and the core of the charge stays isentropic, so its temperature follows from the measured pressure alone. The core temperature at TDC, \(T_c\), solves

$$
\int_{T_0}^{T_c} \frac{\gamma}{\gamma - 1} \frac{dT}{T} = \ln\frac{P_c}{P_0}
$$

where \(\gamma\) is the temperature-dependent ratio of specific heats and \(P_c\) the measured pressure at TDC. In Cantera, an isentropic compression is a change of state at fixed entropy, so the integral becomes one line, `gas.SP = s0, Pc`:

```python
import pantera as pt

SPECIES = ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2", "AR"]
gas = pt.subset_mechanism("SanDiego.yaml", SPECIES)

def core_temperature(gas, P0_torr, Pc_bar):
    gas.TPX = 298.0, P0_torr * pt.one_atm / 760.0, "H2:2, O2:1, N2:2.9, AR:10.1"
    gas.SP = gas.s, Pc_bar * 1e5
    return gas.T

core_temperature(gas, 640.0, 29.8)   # 1007.1 K
core_temperature(gas, 705.8, 29.8)   # 974.8 K
```

With \(P_c = 29.8\) bar read off Figure 18, the core temperatures come out 3 K and 2 K below the paper's 1010.5 K and 977 K. The ratio of the specific volumes before and after the isentropic compression is the effective compression ratio: 10.33 for the run at 640 Torr and 9.68 for the run at 705.8 Torr.

## Effective volume

The paper models heat loss with an effective volume \(V_{\mathrm{eff}}(t)\): the volume an isentropic core would need to follow the measured pressure. Before TDC, a fitted constant volume \(V_{\mathrm{add}}\) is added to the geometric volume \(V_g(t)\). After TDC, the effective volume grows by a fitted polynomial \(v_p(t)\), fitted to the non-reactive run through the adiabatic expansion \(v_{\exp}(t) = (P(0)/P(t))^{1/\gamma}\):

$$
V_{\mathrm{eff}}(t) = V_g(t) + V_{\mathrm{add}} \quad (t \le 0), \qquad
V_{\mathrm{eff}}(t) = V_{\mathrm{eff}}(0)\, v_p(t) \quad (t > 0)
$$

The paper gives no volume trace and no values for \(V_{\mathrm{add}}\) or \(v_p(t)\). The script builds the effective volume straight from pressure values read off Figure 18: the compression stroke from -15 ms to TDC, which is the same for both runs, and the mean of the two non-reactive curves after TDC. At each reading, an isentropic compression from \((T_0, P_0)\) to the read pressure gives the volume ratio \(V/V_0\):

```python
def isentropic_volume_ratio(gas, P0_torr, P_bar):
    initial_state(gas, P0_torr)
    s0, v0 = gas.s, gas.v
    gas.SP = s0, P_bar * 1e5
    return gas.v / v0
```

The swept volume of the 2-inch bore over the 10-inch stroke sets the scale, and `effective_volume()` interpolates \(\ln V\) linearly between the readings. The function it returns takes the time after TDC in seconds and returns the volume in m³.

## Compression run

`pt.CompressionPC` is a piston-cylinder reactor whose volume follows a function of time. The run starts at the first reading, -15 ms and 2.19 bar, from the state on the isentrope through \((T_0, P_0)\), so the reactor's clock runs 15 ms ahead of the figure's time axis:

```python
V_eff = effective_volume(gas, P0_torr)
t_start = -0.015
initial_state(gas, P0_torr)
gas.SP = gas.s, 2.19e5

pc = pt.CompressionPC(gas, volume=lambda t: V_eff(t + t_start))
net = pt.PanteraReactorNet([pc])
net.atol = 1e-18
net.max_time_step = 1e-4
```

The absolute tolerance of `1e-18` keeps the radical pool growing during the induction period; the [Hydrogen Ignition Delay](hydrogen-ignition-delay.md#ignition-delay) tutorial explains why. The maximum time step keeps the recorded trace smooth enough for a derivative.

`net.advance_until(condition, t_max)` steps the network until `condition(reactor)` returns true. The condition runs after every step, so it also records the trace, and it stops the run once the pressure passes twice its TDC value:

```python
times, pressures = [], []

def record(r):
    times.append(net.time + t_start)
    pressures.append(r.P)
    return r.P > 2.0 * 29.8e5

net.advance_until(record, 0.03 - t_start)
```

The ignition delay is the time after TDC at which \(dP/dt\) peaks.

## Non-reactive run

The non-reactive run turns every reaction off with Cantera's `gas.set_multiplier(0.0)`, which multiplies every rate constant by zero, and puts the reactions back afterward with `gas.set_multiplier(1.0)`. Because the effective volume comes from the non-reactive readings, the non-reactive run passes through every reading by construction. The plot at the end shows the readings as circles on the gray non-reactive curve.

## Heat-transfer wall

The paper names a second way to model heat loss: a heat-loss term in the energy equation. Pantera's `heat_loss=` argument adds a wall with heat transfer coefficient \(h\) [W/m²/K] between the reactor and a reservoir at the wall temperature. The script keeps the effective volume up to TDC, then holds the volume at its TDC value and lets the wall carry the heat loss:

```python
pc = pt.CompressionPC(
    gas,
    volume=lambda t: V_eff(min(t + t_start, 0.0)),
    heat_loss=dict(h=0.0, area=wall_area, T_wall=298.0),
)
...
net.advance_until(record, -t_start)                   # to TDC
pc.heat_loss_wall.heat_transfer_coeff = h             # wall on after TDC
net.advance_until(record, 0.03 - t_start)
```

`wall_area` is the chamber surface at TDC, the two end faces plus the cylinder wall. `fit_heat_transfer()` bisects on \(h\) until the non-reactive pressure 22 ms after TDC matches the last reading, 25.85 bar. The fit gives \(h = 366\) W/m²/K for the run at 640 Torr and 397 W/m²/K for the run at 705.8 Torr.

The two models give the same pressure decay and different temperatures. The effective volume expands the core isentropically, so a pressure drop of \(\Delta P / P\) lowers the core temperature by only \((\gamma - 1)/\gamma\) of that fraction, about a third for this argon-rich mixture. The heat-transfer wall cools the whole charge at constant volume, where temperature falls in proportion to pressure. In the non-reactive run at 705.8 Torr, 10 ms after TDC, the effective volume leaves the core at 948.8 K and 27.5 bar, and the wall leaves the gas at 912.7 K and 27.9 bar.

## Results

The full script below runs both heat-loss models at both conditions in about 7 s. The ignition delays after TDC, with the experiment and the paper's three mechanisms read off Figure 18:

| Model | 640 Torr [ms] | 705.8 Torr [ms] |
|:---|---:|---:|
| Experiment | 4.3 | 13.8 |
| O'Conaire et al. 2004 | 4.3 | 14.9 |
| Li et al. 2004 | 5.2 | 18.9 |
| Davis et al. 2005 | 5.7 | 22.0 |
| Pantera, effective volume | 3.9 | 8.9 |
| Pantera, heat-transfer wall | 4.7 | 16.3 |

With the paper's effective-volume model, Pantera's San Diego mechanism ignites the run at 640 Torr 9% early and the run at 705.8 Torr 36% early. The 33 K drop in core temperature between the two runs more than doubles the delay in the experiment and in every model. At 29.8 bar the crossover temperature of this hydrogen mechanism is 1341 K (see [Hydrogen Ignition Delay](hydrogen-ignition-delay.md#crossover-temperature)), so both runs sit well below crossover. Below crossover, H + O2 + M -> HO2 + M takes most of the H atoms, ignition waits on the slow HO2 and H2O2 chemistry, and the mechanisms disagree most on those rates. The spread among the paper's three mechanisms, from 14.9 to 22.0 ms at 705.8 Torr, comes from that HO2 and H2O2 chemistry.

The script also saves the plot to `rapid_compression_machine.png`. Solid curves use the effective volume, dashed curves the heat-transfer wall, the gray curve is the non-reactive run, circles mark the pressures read off Figure 18, and dotted lines mark the measured ignition times:

![Pressure against time after top dead center from -15 to 23 ms. The compression curve rises from 2 bar to 29.8 bar at TDC through the circles read off Figure 18, then the gray non-reactive curve falls slowly to 26 bar at 22 ms through more circles. The run at 640 Torr ignites at 3.9 ms with the effective volume and 4.7 ms with the heat-transfer wall, on either side of the measured 4.3 ms. The run at 705.8 Torr ignites at 8.9 ms with the effective volume and 16.3 ms with the heat-transfer wall, on either side of the measured 13.8 ms.](img/rapid-compression-machine.png)

**Figure 3.** Pressure against time for both runs, with the effective volume and with the heat-transfer wall, against readings of the paper's Figure 18.

## Limits

This tutorial is for teaching and demonstration only. It shows how to set up the paper's RCM simulation in Pantera: the adiabatic core, the effective volume, the compression run, and a second heat-loss model. The differences from Figure 18 are not findings about which mechanism or heat-loss model is right. The differences below are starting points for anyone who wants to analyze the disagreement:

- **Mechanism:** the script runs Pantera's bundled `SanDiego.yaml`, not any of the paper's three mechanisms. Below the hydrogen crossover temperature the delay depends on the HO2 and H2O2 rates, where the mechanisms differ.
- **Figure readings:** every pressure and ignition time comes from reading Figure 18 pixel by pixel from the published PDF, to within about 0.2 bar and 0.2 ms. The two non-reactive curves differ by about 0.5 bar at 22 ms, and the figure does not say which curve belongs to which run, so the script uses their mean for both runs.
- **Volume trace:** the paper gives no volume data and no values for its fitted \(V_{\mathrm{add}}\) and \(v_p(t)\). The script's effective volume comes from the read pressures through the isentropic relation, which is what the paper's fit reproduces, and starts at -15 ms, the left edge of the figure.
- **Heat-transfer wall:** the wall uses one heat transfer coefficient, fitted at one time, over a fixed chamber surface. The wall model cools the whole charge, against the adiabatic core hypothesis that the paper's piston crevice is built to support.

## Full script

The script lives at `docs/tutorials/rapid_compression_machine.py` in the Pantera repository. Run `python rapid_compression_machine.py` to print the core temperatures and the ignition delays, and to save the plot.

```python
--8<-- "docs/tutorials/rapid_compression_machine.py"
```
