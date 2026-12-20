# Quickstart

This example takes a bottled gas, puts the gas in a piston-cylinder configuration, and advances the configuration in time.

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)          # stoichiometric CH4/air at 1 atm, 298.15 K
g.TP = 1200, pt.one_atm             # heat the mixture so it ignites

pc = pt.PistonCylinderConfig(contents=g)
pc.advance(0.01)                    # integrate 10 ms

print(pc.T, pc.P)                   # post-ignition state
```

- `pt.MethaneAir(phi=1.0)` returns a `cantera.Solution` holding methane and air at an equivalence ratio of 1.0, using the GRI 3.0 mechanism. See [Gases](gases.md).
- `pt.PistonCylinderConfig` builds a reactor, a piston wall, an environment reservoir, and a reactor network in one call. See [Configurations](configurations.md).
- `pc.advance(0.01)` integrates the network to t = 0.01 s, and `pc.T` and `pc.P` read the reactor's temperature and pressure.

The same pattern works with a bare reactor in place of a piston-cylinder:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

cfg = pt.Configuration(contents=g)
cfg.advance(0.01)
print(cfg.T, cfg.P)
```
