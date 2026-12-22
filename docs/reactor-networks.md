# Reactor Networks

The `pantera.configurations` subpackage holds reactor networks: subclasses of `cantera.ReactorNet` that build their reactors, walls, and flow devices in one call. Every `cantera.ReactorNet` method, such as `advance()`, `step()`, and `time`, works on a Pantera network.

- `PanteraReactorNet` is the base class. It takes any list of reactors and keeps the list as `net.reactors`.
- `SingleReactorNet` builds one `PanteraReactor` and keeps that reactor as `net.reactor`.
- `PistonCylinderNet` builds one piston-cylinder reactor.
- `StirredReactorNet` builds one reactor with an inlet and an outlet.

## `PanteraReactorNet`

`PanteraReactorNet` takes a list of reactors and integrates all of the reactors together. A network with more than one reactor subclasses `PanteraReactorNet`: the subclass's `__init__` builds the reactors and the walls or flow devices that join the reactors, then passes the reactor list to `super().__init__()`. The [custom network example](#custom-network-example-subclassing-panterareactornet) writes such a subclass.

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

r = pt.PanteraReactor(g)
net = pt.PanteraReactorNet([r])
net.advance(0.01)
print(net.reactors[0].T)
```

### Time history

`net.run(t_end, n_points=200)` advances the network to `t_end` and returns a `cantera.SolutionArray` holding the reactor state at `n_points` evenly spaced times, from the current network time to `t_end`. The array has an extra column `t` for the time of each saved state:

```python
states = net.run(0.05, n_points=200)
for t, T in zip(states.t[::50], states.T[::50]):
    print(f"{t:.4f} s  {T:7.1f} K")
print(states.P[-1], states('OH').X[-1])
```

### Stop condition

`net.advance_until(condition, t_max)` steps the network until `condition(reactor)` returns true, and returns the network time at that step. If the network reaches `t_max` first, the method returns `None`:

```python
t = net.advance_until(lambda r: r.T > 1500, t_max=1.0)
```

Both methods act on `net.reactors[0]` by default, or on `net.reactor` in `SingleReactorNet` and its subclasses. Pass `reactor=` to record or test a different reactor in the network.

## `SingleReactorNet`

```mermaid
flowchart LR
    gas["gas (cantera.Solution)"]
    subgraph net["SingleReactorNet"]
        reactor["net.reactor (PanteraReactor)"]
    end
    gas --> reactor
```

`SingleReactorNet` builds one `PanteraReactor` from the gas you pass and keeps that reactor as `net.reactor`:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

net = pt.SingleReactorNet(contents=g)   # builds PanteraReactor(g) + ReactorNet([reactor])
net.advance(0.01)                       # ReactorNet method
print(net.reactor.T)                    # the PanteraReactor inside the network
print(net.T)                            # shortcut that reads net.reactor.T
```

The properties `T`, `P`, `X`, `Y`, and `params` on the network read and write the values of `net.reactor`. Cantera's own pattern builds the reactor and the network in two steps:

```python
import cantera as ct

reactor = ct.Reactor(g)
net = ct.ReactorNet([reactor])
net.advance(0.01)
```

## `PistonCylinderNet`

```mermaid
flowchart TB
    gas["gas"]
    subgraph net["PistonCylinderNet"]
        direction TB
        subgraph integrated["integrated by the network"]
            reactor["net.reactor (PistonCylinder)"]
        end
        subgraph fixed["held fixed"]
            env["net.reactor.env (Reservoir)"]
        end
        reactor <-->|"net.reactor.w (piston)"| env
    end
    gas --> reactor
```

`PistonCylinderNet` builds a `PistonCylinder` reactor (a reactor, a piston wall, and an environment reservoir) in place of a bare `PanteraReactor`, and keeps that reactor as `net.reactor`. The network integrates the reactor's state. The environment reservoir keeps its temperature, pressure, and composition for the whole run.

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

net = pt.PistonCylinderNet(contents=g)
net.advance(0.01)
print(net.reactor.T, net.reactor.P)
```

Cantera's pattern for the same piston-cylinder:

```python
import cantera as ct

reactor = ct.Reactor(g)
env = ct.Reservoir(g)
w = ct.Wall(reactor, env)
w.expansion_rate_coeff = 1.0e6
w.area = 1.0
net = ct.ReactorNet([reactor])
net.advance(0.01)
```

The pressure difference across the wall drives the volume change through the expansion coefficient \(K\) and wall area \(A\):

$$
\frac{dV}{dt} = K A \left(P_\text{left} - P_\text{right}\right)
$$

`PistonCylinderNet` accepts an `environment` gas for the reservoir side of the wall. See [Reactors](reactors.md) for the isobaric, isochoric, and prescribed-compression piston variants.

## `StirredReactorNet`

```mermaid
flowchart LR
    subgraph net["StirredReactorNet"]
        direction LR
        inlet["net.inlet (Reservoir)"]
        reactor["net.reactor (PanteraReactor)"]
        exhaust["net.exhaust (Reservoir)"]
        inlet -->|"net.inlet_mfc"| reactor
        reactor -->|"net.outlet_pc"| exhaust
    end
```

In a perfectly stirred reactor, fresh gas flows in, mixes with the reactor contents at once, and leaves at the reactor's state. Combustion studies use the perfectly stirred reactor as their standard open-flow model. `StirredReactorNet` builds a perfectly stirred reactor from two flow devices, `net.inlet_mfc` (a `MassFlowController`) and `net.outlet_pc` (a `PressureController`):

- A mass flow controller feeds `net.reactor` from the `net.inlet` reservoir at `reactor.mass / residence_time`.
- A pressure controller drains `net.reactor` into the `net.exhaust` reservoir, which sits at the inlet pressure.

```python
import pantera as pt

inlet = pt.MethaneAir(phi=1.0)      # fresh gas at 298.15 K
burned = pt.MethaneAir(phi=1.0)
burned.equilibrate('HP')            # start the reactor lit

net = pt.StirredReactorNet(burned, inlet=inlet, residence_time=1e-3)
net.advance(0.05)
print(net.T)                        # about 2000 K
```

The reactor starts from equilibrium products so that the flame is lit. A shorter residence time lowers the steady temperature, and below about 80 microseconds the flame blows out and the reactor cools to the inlet temperature. With no `inlet` gas, the inlet holds a copy of `contents`.

### Reactor pressure

`StirredReactorNet` runs the reactor at the inlet gas's pressure. The pressure controller drains the reactor into an exhaust reservoir held at the inlet pressure, so any pressure difference between the reactor and the inlet bleeds off through the outlet. To study a stirred reactor at 2 atm, set the inlet gas to 2 atm.

!!! warning "Reactor contents at a different pressure from the inlet"
    The mass flow controller feeds gas at `reactor.mass / residence_time` whatever the inlet pressure, so the inlet pressure sets the reactor pressure only through the exhaust reservoir. When `contents` starts at a different pressure from `inlet`, the reactor starts at the `contents` pressure and relaxes to the inlet pressure over the first few residence times. For methane-air contents at 1 atm, a 2 atm inlet, and a 1 ms residence time, the reactor passes 1.99 atm at 1.8 ms. Equilibrate `contents` at the inlet pressure to skip that startup transient:

    ```python
    burned = pt.MethaneAir(phi=1.0)
    burned.TP = 300, 2 * pt.one_atm
    burned.equilibrate('HP')
    ```

## Custom network example: subclassing `PanteraReactorNet`

```mermaid
flowchart LR
    subgraph net["HotColdNet (user-written PanteraReactorNet subclass)"]
        direction LR
        hot["net.hot (PanteraReactor)"]
        cold["net.cold (PanteraReactor)"]
        hot <-->|"net.wall (Wall, heat transfer coefficient U)"| cold
    end
```

This section shows how to write your own network by subclassing `PanteraReactorNet`, using `HotColdNet` as the example: a hot reactor and a cold reactor joined by a heat-conducting wall. You define the class in your own code. Its `__init__` builds both reactors and the wall, then passes both reactors to the base class, and the subclass inherits `advance()`, `run()`, and `advance_until()`:

```python
import cantera as ct
import pantera as pt


class HotColdNet(pt.PanteraReactorNet):
    def __init__(self, hot, cold, U=500.0, area=1.0):
        self.hot = pt.PanteraReactor(hot)
        self.cold = pt.PanteraReactor(cold)
        self.wall = ct.Wall(self.hot, self.cold, A=area, U=U)
        super().__init__([self.hot, self.cold])


hot = pt.GRI30()
hot.TPX = 1000, pt.one_atm, "N2:1"
cold = pt.GRI30()
cold.TPX = 300, pt.one_atm, "N2:1"

net = HotColdNet(hot, cold)
history = net.run(10.0, reactor=net.cold)   # time history of the cold reactor
print(net.hot.T, net.cold.T)                # both about 472 K
```
