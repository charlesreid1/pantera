# Reactors

The `pantera.reactors` subpackage holds reactor classes that extend Cantera's `ct.Reactor`.

## Reactors and reactor networks

Cantera separates `Reactor` and `ReactorNet`. A reactor supplies the source terms for a set of ordinary differential equations (ODEs). Adding reactors, inlets, and outlets to a `ReactorNet` builds the full equation set, and the `ReactorNet` is the ODE integrator you call `advance(t)` on.

Pantera reactors inherit from `ct.Reactor`, so a Pantera reactor works anywhere Cantera accepts a reactor. Most modeling work happens at the network level, which Pantera builds with [`PanteraReactorNet` and its subclasses](reactor-networks.md).

## `PanteraReactor`

`PanteraReactor` is a `ct.Reactor` subclass with these additions:

- `r.P` and `r.X` properties. Cantera's reactor exposes `r.T` and `r.Y` directly, but pressure and mole fractions normally go through the reactor's phase object.
- `r._contents`, which returns the reactor's phase object.
- A `params` dict for user-defined problem parameters, plus a `problemSetup()` hook that subclasses override to validate or fill in defaults.

```python
import pantera as pt

# With no contents, the reactor holds Air() at 298.15 K and 1 atm.
pr = pt.PanteraReactor()

# With a gas and user parameters:
g = pt.GRI30()
g.TPX = 898.15, pt.one_atm, "C2H6:1.0, O2:4.0"
pr = pt.PanteraReactor(g, params={'aidt_target': 1e-3})
```

`make_rxnpath(element, file_name)` writes a reaction pathway diagram for one element as a Graphviz `.dot` file.

## Piston-cylinder reactors

A piston-cylinder reactor is a reactor plus a `ct.Wall` (the piston) and an environment `ct.Reservoir`. The wall's expansion coefficient \(K\) sets how fast the reactor volume responds to pressure differences:

$$
\frac{dV}{dt} = K A \left(P_\text{left} - P_\text{right}\right)
$$

- `PistonCylinder` (alias `PC`): the base class, with no wall parameters set. With no `environment` argument, the environment is air at the reactor's temperature and pressure.
- `IsobaricPC`: a weightless piston with a large expansion coefficient (`K = 1e6`), which holds the reactor at constant pressure.
- `IsochoricPC`: a rigid piston with `K = 0`, which holds the reactor at constant volume.
- `CompressionPC`: a piston driven by a volume-versus-time function `volume(t)` in m³, for engine compression strokes and rapid compression machines (lab devices that compress a gas mixture in milliseconds to study ignition).

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

constant_p = pt.IsobaricPC(contents=g)
constant_v = pt.IsochoricPC(contents=g)
```

`CompressionPC` sets the reactor volume to `volume(0)` and moves the piston at the rate `dV/dt`, taken as a central difference of `volume(t)`. This example compresses air 10:1 in 10 ms:

```python
import pantera as pt

g = pt.Air()
V0 = 1.0e-3   # m^3

def volume(t):
    return V0 * (1.0 - 0.9 * min(t, 0.01) / 0.01)

pc = pt.CompressionPC(contents=g, volume=volume)
net = pt.ReactorNet([pc])
net.advance(0.01)
print(pc.volume, pc.T)   # 1e-4 m^3, about 723 K
```

## `AutoignitionReactor`

`AutoignitionReactor` is a `PanteraReactor` built on Cantera's `ConstPressureReactor`, for constant-pressure autoignition studies. `ConstPressureReactor` holds the pressure constant without a piston and makes no ideal-gas assumption: the reactor's state is its mass, enthalpy, and mass fractions, and the gas phase's own equation of state gives the temperature, so a Redlich-Kwong or Peng-Robinson phase works the same way as an ideal gas. The autoignition delay time is the time at which `dT/dt` peaks. The constructor reads an initial composition from `params['X']` or `params['Y']`.

`autoignition_time(t_max=1.0)` steps the reactor in a `PanteraReactorNet` until `dT/dt` peaks and returns the time of the peak, or `None` if the mixture has not ignited by `t_max`. The mixture counts as ignited once its temperature has risen 400 K above the starting temperature and `dT/dt` has fallen below 10% of its peak, so a mixture that heats up by less than 400 K, such as a very lean mixture, returns `None`:

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)
g.TP = 1200, pt.one_atm

r = pt.AutoignitionReactor(contents=g)
print(r.autoignition_time())   # about 0.0455 s
```

!!! note "Absolute tolerance for radicals"
    `autoignition_time()` sets the absolute tolerance of the network it builds to `net.atol = 1e-18`, below Cantera's default of `1e-15`. During the induction period, radical mass fractions such as H, O, and OH sit near `1e-16`, for a mixture that starts with no radicals and for a mixture seeded with H atoms at a mass fraction below `1e-15`. At the default tolerance the integrator treats mass fractions below `1e-15` as noise and can take steps so large that the radicals stay pinned near `1e-16` instead of growing. Ignition is the exponential growth of that radical pool through chain branching, so pinned radicals delay ignition: hydrogen-air started at exactly 1000 K ignites 11% late at the default tolerance, and in one run its OH mole fraction stayed at `5e-16` for 10 ms. At `1e-18` the integrator resolves the radicals and the delay falls between the delays at 999 K and 1001 K. When you pass your own network with `autoignition_time(net=net)`, the method leaves that network's tolerance alone, so set `net.atol = 1e-18` yourself:

    ```python
    r = pt.AutoignitionReactor(contents=g)
    net = pt.PanteraReactorNet([r])
    net.atol = 1e-18
    print(r.autoignition_time(net=net))
    ```

## Adiabatic and isothermal reactors

A Pantera reactor passes Cantera's `energy` keyword through its constructor:

```python
import pantera as pt

g = pt.Solution('gri30.yaml')
g.TPX = 898.15, pt.one_atm, "C2H6:1.0, O2:4.0"

adiabatic = pt.PanteraReactor(g, energy='on')
isothermal = pt.PanteraReactor(g, energy='off')
```

Or set `energy_enabled` after construction:

```python
pr = pt.PanteraReactor(g)
pr.energy_enabled = False   # isothermal
```

## Heat loss

Between the adiabatic and isothermal cases, a real vessel loses heat through its walls. The `heat_loss` argument adds a `ct.Wall` with heat transfer coefficient `h` (W/m²·K) and area `area` (m²) between the reactor and a reservoir held at `T_wall` (K), so the reactor loses heat in proportion to its temperature difference from the wall:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1000, pt.one_atm, "H2:2, O2:1, N2:4"

r = pt.PanteraReactor(g, heat_loss=dict(h=50.0, area=0.01, T_wall=300.0))
```

The wall and the reservoir are `r.heat_loss_wall` and `r.heat_loss_env`. Every Pantera reactor class takes `heat_loss`, including the piston-cylinder reactors, and `r.add_heat_loss(h, area, T_wall)` adds a heat-loss wall after construction.

## Sensitivity report

A sensitivity coefficient measures how much an output, such as temperature, changes when one reaction's rate changes. Pantera reports the normalized coefficient, `d ln(output) / d ln(k)`, where `k` is the reaction's rate constant.

`r.sensitivity_report(net, t_end, species='T', top=10)` registers every reaction of `r` for sensitivity analysis, advances `net` to `t_end`, and returns the `top` reactions with the largest coefficients as `(equation, coefficient)` pairs:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1000, pt.one_atm, "H2:2, O2:1, N2:4"

r = pt.PanteraReactor(g)
net = pt.ReactorNet([r])

for equation, s in r.sensitivity_report(net, 3e-4, top=3):
    print(f"{s:7.3f}  {equation}")
#   3.207  H + O2 <=> O + OH
#  -1.144  H + O2 + N2 <=> HO2 + N2
#  -0.850  H + O2 + M <=> HO2 + M
```

`species='T'` reports temperature sensitivities, and a species name such as `'OH'` reports sensitivities of that species' mass fraction. Pass a network that has not been advanced yet, because Cantera registers sensitivity parameters only before integration starts. Pantera computes the temperature coefficients from the reactor's mass, internal energy, and mass fraction sensitivities, assuming an ideal gas.
