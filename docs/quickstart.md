# Quickstart

This example takes a bottled gas, puts the gas in a piston-cylinder reactor network, and advances the network in time.

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)          # stoichiometric CH4/air at 1 atm, 298.15 K
g.TP = 1200, pt.one_atm             # heat the mixture so it ignites

net = pt.PistonCylinderNet(contents=g)
net.advance(0.01)                   # integrate 10 ms

print(net.reactor.T, net.reactor.P) # post-ignition state
```

- `pt.MethaneAir(phi=1.0)` returns a `cantera.Solution` holding methane and air at an equivalence ratio of 1.0, using the GRI 3.0 mechanism. See [Gases](gases.md).
- `pt.PistonCylinderNet` builds a reactor, a piston wall, an environment reservoir, and a reactor network in one call, and keeps the reactor as `net.reactor`. See [Reactor Networks](reactor-networks.md).
- `net.advance(0.01)` integrates the network to t = 0.01 s, and `net.reactor.T` and `net.reactor.P` read the reactor's temperature and pressure.

The same pattern works with a bare reactor in place of a piston-cylinder:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

net = pt.SingleReactorNet(contents=g)
net.advance(0.01)
print(net.reactor.T, net.reactor.P)
```
