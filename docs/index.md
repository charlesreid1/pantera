---
hide:
  - navigation
---

# Pantera

Pantera is a toolbox for using and extending [Cantera](https://cantera.org/) in Python. Cantera is an object-oriented toolkit for chemical kinetics, thermodynamics, and transport. Pantera adds ready-made gas mixtures, reactor classes with shortcuts for common engineering calculations, and configurations that set up and integrate a reactor network in one call.

!!! warning "Beta software"
    Pantera is beta software, and its interfaces may change between releases.

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)          # stoichiometric CH4/air at 1 atm, 298.15 K
g.TP = 1200, pt.one_atm             # heat the mixture so it ignites

pc = pt.PistonCylinderConfig(contents=g)
pc.advance(0.01)                    # integrate 10 ms
print(pc.T, pc.P)
```

## Guide

<div class="grid cards" markdown>

-   :material-download:{ .lg .middle } **Installation**

    ---

    Python and Cantera versions, and installing Pantera with pip.

    [:octicons-arrow-right-24: Installation](installation.md)

-   :material-rocket-launch:{ .lg .middle } **Quickstart**

    ---

    Ignite a methane-air mixture in a piston-cylinder in five lines.

    [:octicons-arrow-right-24: Quickstart](quickstart.md)

-   :material-gas-cylinder:{ .lg .middle } **Gases**

    ---

    Bottled gases, composition format converters, and gas mixing.

    [:octicons-arrow-right-24: Gases](gases.md)

-   :material-flask-outline:{ .lg .middle } **Reactors**

    ---

    `PanteraReactor`, piston-cylinder reactors, and the autoignition reactor.

    [:octicons-arrow-right-24: Reactors](reactors.md)

-   :material-sitemap:{ .lg .middle } **Configurations**

    ---

    Reactor networks you build like a reactor and advance like a network.

    [:octicons-arrow-right-24: Configurations](configurations.md)

-   :material-file-tree:{ .lg .middle } **Mechanisms**

    ---

    The reaction mechanism files bundled with Pantera.

    [:octicons-arrow-right-24: Mechanisms](mechanisms.md)

-   :material-wrench:{ .lg .middle } **Cantera Extensions**

    ---

    Helper methods Pantera adds to `cantera.Solution`, and the `pt` namespace.

    [:octicons-arrow-right-24: Cantera Extensions](cantera-extensions.md)

-   :material-api:{ .lg .middle } **API Reference**

    ---

    Every public class and function, generated from the docstrings.

    [:octicons-arrow-right-24: API Reference](api/index.md)

</div>
