---
hide:
  - navigation
---

# Pantera

Pantera is a toolbox for using and extending [Cantera](https://cantera.org/) in Python. Cantera is an object-oriented toolkit for chemical kinetics, thermodynamics, and transport. Pantera adds ready-made gas mixtures, reactor classes with shortcuts for common engineering calculations, and reactor networks that set up and integrate in one call.

!!! warning "Beta software"
    Pantera is beta software, and its interfaces may change between releases.

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)          # stoichiometric CH4/air at 1 atm, 298.15 K
g.TP = 1200, pt.one_atm             # heat the mixture so it ignites

net = pt.PistonCylinderNet(contents=g)
net.advance(0.01)                   # integrate 10 ms
print(net.reactor.T, net.reactor.P)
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

    Bottled gases for any fuel and for humid air, composition format converters, and enthalpy-conserving gas mixing.

    [:octicons-arrow-right-24: Gases](gases.md)

-   :material-flask-outline:{ .lg .middle } **Reactors**

    ---

    `PanteraReactor`, piston-cylinder reactors, and the autoignition reactor.

    [:octicons-arrow-right-24: Reactors](reactors.md)

-   :material-sitemap:{ .lg .middle } **Reactor Networks**

    ---

    `PanteraReactorNet` and its single-reactor, piston-cylinder, and stirred-reactor subclasses, with time histories and stop conditions.

    [:octicons-arrow-right-24: Reactor Networks](reactor-networks.md)

-   :material-file-tree:{ .lg .middle } **Mechanisms**

    ---

    The bundled mechanism files, Chemkin import, and species-subset mechanisms.

    [:octicons-arrow-right-24: Mechanisms](mechanisms.md)

-   :material-graph:{ .lg .middle } **Graphs**

    ---

    Reaction networks as graphs: species graphs from a mechanism, element-flux and Directed Relation Graph (DRG) graphs from a gas state, path searches, centrality, the complex graphs and deficiency of chemical reaction network theory, and Graphviz export, on NumPy alone.

    [:octicons-arrow-right-24: Graphs](graphs.md)

-   :material-wrench:{ .lg .middle } **Cantera Extensions**

    ---

    Helper methods Pantera adds to `cantera.Solution`, and the `pt` namespace.

    [:octicons-arrow-right-24: Cantera Extensions](cantera-extensions.md)

</div>

## Tutorials

Each tutorial rebuilds one figure from a published paper in Pantera, from the paper's setup to one script.

<div class="grid cards" markdown>

-   :material-fire-circle:{ .lg .middle } **Stirred Reactor Blowout Curve**

    ---

    Reactor temperature against residence time down to blowout, after the Sandia PSR report (Glarborg et al. 1986).

    [:octicons-arrow-right-24: Stirred Reactor Blowout Curve](tutorials/stirred-reactor-blowout.md)

-   :material-thermometer-high:{ .lg .middle } **Adiabatic Flame Temperature**

    ---

    Flame temperature and equilibrium products of a liquid fuel blend in preheated air, after example 3 of NASA's CEA manual (McBride and Gordon 1996), then sweeps for several fuels and humid air.

    [:octicons-arrow-right-24: Adiabatic Flame Temperature](tutorials/adiabatic-flame-temperature.md)

-   :material-timer-sand:{ .lg .middle } **Hydrogen Ignition Delay**

    ---

    Hydrogen-air ignition delay at 1, 10, and 50 atm with detailed and skeletal chemistry, the crossover temperature, and branching sensitivity, after Sánchez and Williams (2014).

    [:octicons-arrow-right-24: Hydrogen Ignition Delay](tutorials/hydrogen-ignition-delay.md)

-   :material-graph-outline:{ .lg .middle } **Skeletal Mechanism by Directed Relation Graph**

    ---

    Patch a published 70-species ethylene mechanism so Cantera can read it, reduce it by directed relation graph, and compare ignition delays, after Lu and Law (2005).

    [:octicons-arrow-right-24: Skeletal Mechanism by Directed Relation Graph](tutorials/ethylene-skeletal-mechanism.md)

-   :material-piston:{ .lg .middle } **Rapid Compression Machine**

    ---

    Hydrogen compressed to 30 bar in a rapid compression machine, with heat loss through an effective volume and through a heat-transfer wall, after Mittal and Sung (2007).

    [:octicons-arrow-right-24: Rapid Compression Machine](tutorials/rapid-compression-machine.md)

-   :material-engine:{ .lg .middle } **HCCI Engine**

    ---

    Natural gas in a Volvo TD100 cylinder with no spark: a single zone against 10 zones at one shared pressure, built as a custom reactor network, after Aceves et al. (2000).

    [:octicons-arrow-right-24: HCCI Engine](tutorials/hcci-engine.md)

-   :material-molecule:{ .lg .middle } **Oxidative Coupling of Methane**

    ---

    A 39-reaction radical gas phase checked against the thesis's own rates, a catalytic rate law for Sn/Li/MgO, and a fixed bed solved across every pellet, after Couwenberg (1995).

    [:octicons-arrow-right-24: Oxidative Coupling of Methane](tutorials/oxidative-coupling-of-methane.md)

-   :material-fire-circle:{ .lg .middle } **Catalytic Ignition on Platinum**

    ---

    Methane-oxygen in a stagnation flow onto a heated platinum foil, with Cantera's 1D flow and Deutschmann's surface mechanism, against the ignition temperatures of Deutschmann et al. (1996).

    [:octicons-arrow-right-24: Catalytic Ignition on Platinum](tutorials/platinum-catalytic-combustion.md)

-   :material-graph:{ .lg .middle } **Mechanism Reduction with Error Propagation**

    ---

    The 857-species LLNL iso-octane mechanism as a directed relation graph: each species' error-propagation coefficient against the error from removing it, after Pepiot-Desjardins and Pitsch (2008).

    [:octicons-arrow-right-24: Mechanism Reduction with Error Propagation](tutorials/drgep-iso-octane.md)

-   :material-graph-outline:{ .lg .middle } **Low- and High-Temperature Iso-Octane Oxidation**

    ---

    Ignition delays of iso-octane-air at 40 bar across the negative-temperature-coefficient region, and carbon flux graphs at 700 K and 1100 K lumped onto the reaction scheme of Curran et al. (2002).

    [:octicons-arrow-right-24: Low- and High-Temperature Iso-Octane Oxidation](tutorials/iso-octane-low-temperature.md)

-   :material-hexagon-outline:{ .lg .middle } **Routes to the First Aromatic Ring**

    ---

    The sooting acetylene flame of Bastin et al. (1989) with USC Mech II: benzene and C4 radical profiles against the measurements, and the carbon routes from acetylene to the first ring, after Miller and Melius (1992).

    [:octicons-arrow-right-24: Routes to the First Aromatic Ring](tutorials/aromatic-ring-formation.md)

-   :material-pipe:{ .lg .middle } **Methane Steam Reforming Kinetics**

    ---

    The Hougen-Watson rate equations of Xu and Froment (1989) as a Cantera mechanism file with Pantera's rate type, in an isothermal packed bed against the paper's steam reforming and methanation measurements.

    [:octicons-arrow-right-24: Methane Steam Reforming Kinetics](tutorials/steam-reforming-mechanism.md)

</div>

## API Reference

<div class="grid cards" markdown>

-   :material-api:{ .lg .middle } **API Reference**

    ---

    Every public class and function, generated from the docstrings.

    [:octicons-arrow-right-24: API Reference](api/index.md)

</div>
