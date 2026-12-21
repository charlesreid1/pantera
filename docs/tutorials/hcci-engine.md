# HCCI Engine

This tutorial rebuilds the single-zone and 10-zone pressure traces of Figure 6 of Aceves et al. (2000): natural gas in one cylinder of a Volvo TD100 engine running in homogeneous charge compression ignition (HCCI) mode at 2 bar boost. An HCCI engine has no spark: a premixed, lean fuel-air charge ignites on its own when the piston compresses it. The 10-zone model splits the charge into zones of different temperature at one shared pressure, and the tutorial builds those zones as a custom `PanteraReactorNet` subclass.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and figure

S. M. Aceves, D. L. Flowers, C. K. Westbrook, J. R. Smith, W. Pitz, R. Dibble, M. Christensen, and B. Johansson, "[A Multi-Zone Model for Prediction of HCCI Combustion and Emissions](https://doi.org/10.4271/2000-01-0327)," SAE Technical Paper 2000-01-0327, SAE 2000 World Congress, Detroit, 2000.

The paper models HCCI in two steps. KIVA, a fluid-mechanics code, runs the engine without combustion and gives the temperature of every part of the charge, from the cold gas in the piston ring crevice to the hot core. The charge is then split into 10 zones by temperature, and HCT, a Lawrence Livermore chemistry code, burns the zones at one shared pressure. Each zone keeps its mass, and the zones interact only through the work they do on each other: a zone that ignites expands and compresses the rest. The paper's 10-zone run takes about 12 hours on a 2000 workstation, and the KIVA run about 30 hours.

The engine and fuel, from the paper's Table 1:

- **Cylinder:** bore 120.65 mm, stroke 140 mm, connecting rod 260 mm, geometric compression ratio 21:1, 1000 rpm.
- **Valves:** intake valve closing (IVC) 13° after bottom dead center, exhaust valve opening (EVO) 39° before bottom dead center.
- **Natural gas, volume %:** methane 91.1, ethane 4.7, propane 1.7, n-butane 1.4, nitrogen 0.6, carbon dioxide 0.5.

Figure 6 compares measured cylinder pressure with the single-zone and 10-zone models for 0, 1, and 2 bar boost. The tutorial takes the 2 bar boost case, the case of the paper's zone figures. Table 2 lists the measured values for that case: intake temperature 323 K, equivalence ratio 0.259, peak pressure 251 bar, peak heat release at 3.0° after top dead center (TDC), 10-90% burn duration 5.3°, and combustion efficiency 92.0%.

## Pantera model

Cantera holds the chemistry and integrates the zones in time, with CVODES, the stiff ODE solver from the SUNDIALS library. Pantera wraps each zone as a piston-cylinder reactor and steps the network. The tutorial script, in plain Python, supplies the engine: the slider-crank geometry, Woschni's heat transfer, the zone temperatures, and the calibration of the intake state.

```mermaid
flowchart TB
    subgraph script["tutorial script: Python"]
        direction TB
        geometry["cylinder_volume(), wall_area(): slider-crank geometry"]
        woschni["Woschni: heat transfer coefficient from crank angle, P, and T"]
        split["zones_at_split(): 10 zone temperatures from Fig. 2"]
        calibrate["calibrate(): intake temperature and pressure matched to Fig. 2 and Fig. 6"]
        engine["MultiZoneEngine: zones, tie walls, update_heat_loss() after every step"]
    end
    subgraph pantera["Pantera"]
        direction TB
        pc["CompressionPC, one per zone: piston wall driven by volume(t), heat-loss wall to 454 K"]
        net["PanteraReactorNet.advance_until(): steps the network and records each step"]
    end
    subgraph cantera["Cantera"]
        direction TB
        gas["Solution: GRI-Mech 3.0 thermodynamics and kinetics"]
        objects["Reactor, Wall, and Reservoir objects"]
        cvodes["ReactorNet: CVODES integrates all zones together"]
    end
    geometry --> pc
    woschni --> engine
    split --> engine
    calibrate --> engine
    engine --> pc
    engine --> net
    pc --> objects
    gas --> objects
    objects --> cvodes
    net --> cvodes
    cvodes --> results["pressure, temperature, and heat release against crank angle"]
```

**Figure 1.** Division of labor in the HCCI model: the tutorial script writes the engine, Pantera supplies the piston-cylinder zones and the stepping, and Cantera supplies the chemistry and the time integration.

- **Zones:** each zone is a [`CompressionPC`](../reactors.md#piston-cylinder-reactors), so each zone has its own piston wall `zone.w`, environment reservoir `zone.env`, and, through `heat_loss=`, a [heat-loss wall](../reactors.md#heat-loss) `zone.heat_loss_wall` to a reservoir at the wall temperature.
- **Shared pressure:** Cantera `Wall` objects with expansion coefficient `K` tie every zone to zone 10. A tie wall moves at \(K A (P_{10} - P_i)\), so a zone that ignites and raises its pressure takes volume from the others until the pressures match again.
- **Piston:** each zone's piston sweeps the zone's share of the cylinder volume, fixed when the zones are made. The tie walls only trade volume between zones, so the zones fill the cylinder at every crank angle.
- **Network:** `MultiZoneEngine` subclasses [`PanteraReactorNet`](../reactor-networks.md#custom-network-example-subclassing-panterareactornet). Its `__init__` builds the zones and the tie walls and passes the zones to the base class, and the subclass adds `update_heat_loss()`, `heat_release_rate()`, and the crank angle. `net.advance_until()` steps the network and records the cycle.
- **Two stages:** a one-zone `MultiZoneEngine` compresses the charge from IVC to 5° before TDC. The 10-zone network and a second one-zone network both start from that state and run to EVO, so the single zone and the 10 zones differ only in the temperature split.

## Engine volume

The slider-crank formula gives the cylinder volume at crank angle \(\theta\), with crank radius \(a\) (half the stroke), connecting rod length \(l\), and clearance volume \(V_c\) (the volume at TDC):

$$
V(\theta) = V_c + \frac{\pi B^2}{4}\left(l + a - a\cos\theta - \sqrt{l^2 - a^2 \sin^2\theta}\right)
$$

```python
def cylinder_volume(theta):
    a = STROKE / 2
    th = np.radians(theta)
    s = a * np.cos(th) + np.sqrt(ROD**2 - (a * np.sin(th)) ** 2)
    return V_CLEAR + PISTON_AREA * (ROD + a - s)
```

With the geometric compression ratio of 21, the volume at IVC, 167° before TDC, comes out 20.8 times the clearance volume, where the paper lists a trapped compression ratio of 19:1. The calibration below matches the compressed state at 5° before TDC, so this difference moves only the calibrated temperature and pressure at IVC. At 1000 rpm the crank turns 6000° per second, and the cycle from IVC to EVO takes 51 ms.

## Woschni heat transfer

After the zones form, the paper uses Woschni's heat transfer correlation, its reference [20]. The correlation gives the heat transfer coefficient from the bore \(B\) [m], pressure \(P\) [kPa], gas temperature \(T\) [K], and a characteristic gas speed \(w\) [m/s]:

$$
h = 3.26\, B^{-0.2} P^{0.8} T^{-0.55} w^{0.8}, \qquad
w = 2.28\, \bar S_p + C_2 \frac{V_d T_r}{P_r V_r} (P - P_m)
$$

Here \(\bar S_p\) is the mean piston speed, \(V_d\) the displaced volume, \(P_r, V_r, T_r\) the state at IVC, and \(P_m\) the motored pressure, the pressure the cylinder would reach with no combustion, taken as an isentrope from IVC. The combustion term uses \(C_2 = 3.24 \times 10^{-3}\) m/s/K after the zones form. The coefficients are the common form of Woschni's correlation, from memory and not checked against Woschni's paper. The tutorial uses Woschni for the compression stroke too, where the paper uses KIVA.

The paper's KIVA run holds the liner, head, and piston at 422 K, 478 K, and 437 K. The script uses one wall at 454 K, those three temperatures weighted by area at TDC.

The coefficient changes with the state, so `update_heat_loss()` sets each zone's heat-loss coefficient after every step, inside the condition that `advance_until()` calls:

```python
def record(z):
    net.update_heat_loss()
    rows.append((net.crank_angle(), z.P, net.mean_temperature(), net.heat_release_rate()))
    return False

net.advance_until(record, seconds(theta_end - theta0))
```

!!! note "Absolute tolerance for engine cycles"
    The network runs with `net.atol = 1e-12`, looser than the `1e-15` of the [Hydrogen Ignition Delay](hydrogen-ignition-delay.md#ignition-delay) tutorial. At `1e-15`, CVODES, the integrator inside Cantera, failed near TDC in engine cycles that barely ignite while the heat-loss coefficient changed between steps. For the single zone here, `1e-12` and `1e-15` give the same crank angle of peak heat release, 5.46°.

## Charge and compression

The charge is the paper's natural gas in air at equivalence ratio 0.259, with the n-butane lumped into propane by carbon atoms because the bundled `gri30.yaml` mechanism has no butane. The paper's Step 7 adjusts the temperature and pressure at IVC, because neither can be measured there. `calibrate()` adjusts them until the one-zone compression reaches two values from the paper at 5° before TDC: the zones' mass-weighted mean temperature from the paper's Figure 2, 1030.4 K, and the measured pressure from Figure 6, 159.3 bar:

```python
T_ivc, P_ivc = 400.0, 3.0e5
for _ in range(6):
    gas, _, _ = compression(T_ivc, P_ivc)
    T_ivc *= T_target / gas.T
    P_ivc *= P_target / gas.P
```

The calibration settles at 359.8 K and 2.801 bar at IVC. The measured intake temperature is 323 K, so the charge picks up 37 K from hot walls and residual gas before IVC.

## Ten zones

The paper's Step 3 splits the mass into 10 zones, coldest first, with half of the zones in 5% of the mass so the crevice and boundary layer are resolved:

| Zone | Mass [%] | Temperature at 5° before TDC [K] |
|---:|---:|---:|
| 1 | 1 | 636 |
| 2 | 1 | 751 |
| 3 | 1 | 908 |
| 4 | 1 | 928 |
| 5 | 1 | 945 |
| 6 | 2 | 967 |
| 7 | 6 | 991 |
| 8 | 17 | 1019 |
| 9 | 30 | 1041 |
| 10 | 40 | 1061 |

The temperatures come from the zone markers of the paper's Figure 2, the KIVA temperature distribution at 5° before TDC, read pixel by pixel from the published PDF to within about 1 K. `zones_at_split()` gives every zone the pressure and composition of the compressed charge at the zone's own temperature:

```python
for m, T in zip(ZONE_MASS, ZONE_T):
    g = pt.Solution(MECH)
    g.TPY = T, gas.P, gas.Y
    zones.append((m, g))
```

The paper's Figure 3 places zones 1-3 in the ring crevice, zones 4-7 in the boundary layer, and zones 8-10 in the core. The script gives Woschni's conductance \(h A\) to zones 1-7, shared by mass, and none to the core. The paper does not say how HCT shares the heat loss among zones, so the sharing is this tutorial's assumption.

## Results

The full script below calibrates the compression and runs both models to EVO in about 1.5 minutes. Pantera's results next to the paper's Table 2, which lists measured values:

| Quantity | Paper, measured | Pantera, 1 zone | Pantera, 10 zones |
|:---|---:|---:|---:|
| Peak pressure [bar] | 251.0 | 270.0 | 276.0 |
| Peak heat release [deg] | 3.0 | 5.5 | 1.8 |
| 10-90% burn duration [deg] | 5.3 | 1.0 | 2.1 |
| Combustion efficiency [%] | 92.0 | 100.0 | 97.0 |

The 10 zones ignite 3.7° earlier than the single zone from the same compressed state, because zones 9 and 10, 70% of the mass, start 11 to 30 K hotter than the mean, and the 10 zones burn twice as long. The 10-zone pressure climbs with the measured trace between 1° and 2°, then peaks 25 bar above the measured 251 bar. The burn lasts 2.1°, against the measured 5.3°: the core zones 8-10, 87% of the mass, sit within 42 K of each other and ignite almost together.

At EVO the 10 zones split into the three groups of the paper's Figure 5:

- **Zones 1-2:** never react, and keep all of their methane, mole fraction 0.022.
- **Zone 3:** reacts partly, with methane at 0.020 and CO at 1.3e-3.
- **Zones 4-10:** burn to completion, with methane below 1e-13 and CO below 2e-8.

The paper finds zones 1 and 2 unreacted, zones 3-5 partly reacted, and zones 6-10 complete. The unburned crevice zones set the combustion efficiency: 97.0% for the 10 zones, against 100% for the single zone, which cannot leave fuel unburned.

The script also saves the plot to `hcci_engine.png`, with the single zone dotted, the 10 zones solid, and circles for the pressures read off the experiment curve of Figure 6:

![Pressure from -30 to 30 degrees for the Volvo TD100 at 2 bar boost. The compression curve passes through the measured points up to 159 bar at -5 degrees. The 10-zone curve rises sharply from 1 degree and peaks near 276 bar at 3.5 degrees, above the measured peak of 254 bar. The single-zone curve stays near 170 bar until 5 degrees, then jumps to 270 bar. Both models follow the measured expansion from 10 degrees on.](img/hcci-engine.png)

**Figure 2.** Cylinder pressure of the single zone and the 10 zones against the experiment in the paper's Figure 6.

## Limits

This tutorial is for teaching and demonstration only. It shows how to set up the paper's multi-zone method in Pantera: the slider-crank volume, the calibrated compression, the zone split, the shared pressure, and the wall heat loss. The differences from the paper's Table 2 and Figure 6 are not findings about the paper's model or the mechanism. The differences below are starting points for anyone who wants to analyze the disagreement:

- **Mechanism:** the script runs GRI-Mech 3.0, 53 species, with n-butane lumped into propane. The paper runs a 179-species natural gas mechanism with species through C4.
- **Temperature history:** the paper's zones follow the KIVA temperature histories until 5% of the heat is released, 3° before TDC, and switch to Woschni after that point. The script has no KIVA run: one zone compresses with Woschni heat transfer, and the zones form at 5° before TDC with the temperatures of Figure 2.
- **Heat loss sharing:** the script gives the wall heat loss to zones 1-7 by mass. Zones 1-3 then cool below 400 K during the expansion stroke.
- **Calibration:** the paper's Step 7 adjusts the IVC temperature to match the measured crank angle of peak heat release. The script matches the mean zone temperature at 5° before TDC instead, so its crank angle of peak heat release is a prediction.
- **Figure readings:** the zone temperatures and pressures come from reading Figures 2 and 6 pixel by pixel, to within about 1 K and 1 bar.

## Full script

The script lives at `docs/tutorials/hcci_engine.py` in the Pantera repository. Run `python hcci_engine.py` to print the calibration, the comparison with Table 2, and the zone states at EVO, and to save the plot.

```python
--8<-- "docs/tutorials/hcci_engine.py"
```
