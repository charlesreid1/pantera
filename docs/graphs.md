# Graphs

`pt.graphs` treats a reaction mechanism as a network of species and analyzes it with graph methods: which species connect to which, where an element flows, which species a target depends on, and which species sit at the center of the network. The module needs only NumPy, which Cantera already requires.

Two abbreviations name the mechanism reduction methods on this page:

- **DRG:** Directed Relation Graph (Lu and Law 2005).
- **DRGEP:** Directed Relation Graph with Error Propagation (Pepiot-Desjardins and Pitsch 2008).

## Graph objects

A `pt.graphs.Graph` holds a list of species names and a square NumPy array of edge weights: `weights[i, j]` is the edge from species `i` to species `j`, and 0 means no edge. Every function below that builds a graph returns a `Graph`, and every search takes one:

- `graph.index(name)`: the row of a species.
- `graph.edges(threshold=0)`: a list of `(source, target, weight)` for every edge above the threshold.
- `graph.subgraph(names)`: the graph restricted to some species.
- `graph.to_dot(threshold=0, digits=3, max_width=None)`: Graphviz DOT text, with edge labels rounded to `digits` significant figures and, when `max_width` is set, line widths from 1 to `max_width` in proportion to the weight.

A `Graph` can also be built by hand, from any names and any square array:

```python
import numpy as np
import pantera as pt

W = np.zeros((3, 3))
W[0, 1], W[1, 2] = 0.5, 0.8
g = pt.graphs.Graph(["A", "B", "C"], W)
g.edges()          # [('A', 'B', 0.5), ('B', 'C', 0.8)]
```

## Species graph

`pt.graphs.species_graph(gas)` builds the network from the mechanism alone, with no gas state: an edge runs from \(A\) to \(B\) for each reaction with \(A\) as a reactant and \(B\) as a product, and from \(B\) to \(A\) as well when the reaction is reversible. The weight counts the reactions behind the edge. Third bodies are not species in this graph, so a diluent that only appears as a third body has no edges:

```python
gas = pt.subset_mechanism("SanDiego.yaml", ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2"])
g = pt.graphs.species_graph(gas)
g                                            # <Graph: 9 species, 42 edges>
pt.graphs.degree(g)["N2"]                    # (0, 0)
pt.graphs.shortest_path(g, "O2", "H2O2")     # ['O2', 'OH', 'H2O2']
```

`degree()` returns the number of edges into and out of each species, and `shortest_path()` finds the path with the fewest edges by breadth-first search.

![The hydrogen-oxygen species graph drawn on a circle: H2, O2, H2O, H, HO2, OH, O, and H2O2 connected by gray lines whose width grows with the number of reactions linking each pair, the thickest between O2 and HO2, H2 and H, and OH and H2O. OH and HO2 are the largest nodes. N2 is gray and has no lines.](img/graphs-species.png)

**Figure 1.** Species graph of the hydrogen-oxygen reactions of the San Diego mechanism. Line width counts the reactions linking each pair of species in either direction, and node size is betweenness centrality. N2 appears only as a third body, so it has no edges. `scripts/draw_graph_figures.py` in the Pantera repository draws Figures 1 to 3 with matplotlib, from the same states as the examples.

## Flux graph

`pt.graphs.flux_graph(gas, element)` weights each edge by the net flux of one element between two species at the gas's current state, in kmol of the element per m³ per second. The fluxes come from Cantera's net rates of progress: in each reaction, each reactant's atoms of the element go first to the product closest to it in composition (fewest atoms of any element gained or lost), so the flux into and out of every species adds up to its net production rate. Only species that contain the element appear. `pt.graphs.element_transfers(gas, element)` computes that assignment of atoms once per mechanism, and `flux_graph(gas, element, transfers)` reuses it across states. Here methane burns in air at constant pressure from 1500 K, and the graph is taken when the gas reaches 1600 K:

```python
gas = pt.Solution("gri30.yaml")
gas.TPX = 1500.0, pt.one_atm, "CH4:1, O2:2, N2:7.52"
reactor = pt.IdealGasConstPressureReactor(gas, clone=False)
net = pt.ReactorNet([reactor])
while reactor.T < 1600.0:
    net.step()

flux = pt.graphs.flux_graph(gas, "C")
flux                                                  # <Graph: 34 species, 142 edges>
sorted(flux.edges(), key=lambda e: -e[2])[:5]
```

The five largest carbon fluxes trace the main oxidation path, CH4 to CH3 to CH3O to CH2O to HCO to CO:

- **CH4 -> CH3:** 1.5
- **HCO -> CO:** 0.736
- **CH2O -> HCO:** 0.716
- **CH3 -> CH3O:** 0.698
- **CH3O -> CH2O:** 0.682

![Carbon flux graph with species placed left to right by their distance from CH4. The thickest arrows run CH4 to CH3, CH3 to CH3O, CH3O to CH2O, CH2O to HCO, and HCO to CO, with thinner arrows on to CO2. A lower branch runs from CH3 through C2H6, C2H5, C2H4, and C2H3 to C2H2, CH2CHO, and CH2CO. CO2 and CO are the largest nodes.](img/graphs-carbon-flux.png)

**Figure 2.** Carbon flux graph at the 1600 K state, with every edge above 1% of the largest flux. Arrow width is the carbon flux, and node size is PageRank. Each species sits in the column of its longest chain of edges from CH4, with one-carbon species above and two-carbon species below.

Three functions turn flux graphs into route shares:

- `pt.graphs.integrated_flux_graph(gas, states, element, weights)` adds up `flux_graph()` over a list of saved states, each multiplied by its weight, such as the time step of an ignition run or the grid spacing of a flame. A route active during only part of a run shows up in the sum.
- `pt.graphs.branching(graph)` divides each edge by the total weight leaving its source species, so the edge from \(A\) to \(B\) becomes the fraction of \(A\)'s element that goes to \(B\). On such a graph, `strongest_paths()` gives the fraction of the source's element that follows the best single route, and `pt.graphs.strongest_path(graph, source, target)` returns that route as a list of species.
- `pt.graphs.lump(graph, groups)` merges species into named groups, such as all four iso-octyl radicals into one node, and adds up the edges between groups. Edges within a group, and species in no group, drop out.

At the 1600 K state, about half of the carbon leaving CH3 goes to CH3O, and the strongest route from CH4 to CO2 follows the main oxidation path:

```python
share = pt.graphs.branching(flux)
share.weights[share.index("CH3"), share.index("CH3O")]   # 0.497
pt.graphs.strongest_path(share, "CH4", "CO2")            # ['CH4', 'CH3', 'CH3O', 'CH2O', 'HCO', 'CO', 'CO2']
```

The [Low- and High-Temperature Iso-Octane Oxidation](tutorials/iso-octane-low-temperature.md) tutorial integrates and lumps the carbon flux of an 857-species mechanism.

## Directed relation graphs

A directed relation graph links each species \(A\) to the species \(B\) it depends on, with an edge weight \(r_{AB}\) between 0 and 1. `pt.graphs` builds the graph at the gas's current state with two definitions of the weight:

- `pt.graphs.drg_graph(gas)`: Eq. (1) of Lu and Law (2005), the share of \(A\)'s production and consumption, added together, that runs through reactions involving \(B\).
- `pt.graphs.drgep_graph(gas)`: Eq. (4) of Pepiot-Desjardins and Pitsch (2008), the net contribution of reactions involving \(B\) to \(A\)'s source term, over the larger of \(A\)'s total production and total consumption. When \(B\) takes part in all of \(A\)'s consumption and \(A\)'s consumption matches its production, this weight is 1 and Eq. (1) gives 1/2.

Three searches pick the species a set of targets depends on:

- `pt.graphs.reachable(graph, sources, threshold)` keeps every species reachable from the sources along edges with \(r_{AB} \geq\) `threshold`. On a `drg_graph()` this search is the DRG reduction method.
- `pt.graphs.strongest_paths(graph, sources)` gives each species the largest product of edge weights along any path from the sources, by a Dijkstra-style search. On a `drgep_graph()` this product is the DRGEP coefficient \(R\), Eqs. (14) and (15) of Pepiot-Desjardins and Pitsch, and keeping species whose \(R\) passes a threshold is the DRGEP selection.
- `pt.graphs.widest_paths(graph, sources)` gives each species the largest weakest-edge weight along any path from the sources. This weight is the threshold above which the DRG search drops the species, Eqs. (12) and (13) of Pepiot-Desjardins and Pitsch, so it ranks species the way DRG does, with no error propagation.

At the 1600 K state above, with methane and oxygen as the targets:

```python
len(pt.graphs.reachable(pt.graphs.drg_graph(gas), ["CH4", "O2"], 0.1))   # 20
R = pt.graphs.strongest_paths(pt.graphs.drgep_graph(gas), ["CH4", "O2"])
sum(c >= 0.1 for c in R.values())                                        # 16
```

DRGEP keeps fewer species at the same threshold, because a weak edge anywhere on a path lowers the product for every species beyond that edge. The full DRGEP method of the paper adds more on top of this coefficient: a scaling of each target's coefficients by how active the target is at each state, group-based coefficients for species removed together, and a check that keeps every remaining intermediate produced and consumed. The [Skeletal Mechanism by Directed Relation Graph](tutorials/ethylene-skeletal-mechanism.md) tutorial runs the DRG reduction over many states.

![Bar chart of DRGEP coefficients R from CH4 and O2 for the 24 species with the largest coefficients, on a log scale, with a dashed line at the 0.1 threshold. Sixteen bars rise above the line. Orange bars mark the species the DRG search keeps at the same threshold, which include C2H3, CH2CHO, and CH2CO below the line.](img/graphs-drg-drgep.png)

**Figure 3.** DRGEP coefficients \(R\) from CH4 and O2 at the 1600 K state. The DRGEP selection keeps the 16 species above the dashed line at a threshold of 0.1. The DRG search at the same threshold keeps 20 species: the 19 orange bars, among them C2H3, CH2CHO, and CH2CO with \(R\) below the threshold, plus C2H2, whose coefficient falls outside the 24 species shown.

## Complex graphs and deficiency

Chemical reaction network theory, developed by Horn, Jackson, and Feinberg in chemical engineering, reads a mechanism's structure alone, with no rate constants, and proves what steady states the mechanism can have. Its graph has a node for each complex, the species on one side of a reaction, such as `A1 + A2`, and an edge for each reaction. The terms below follow Section 2 of M. Feinberg, "Chemical reaction network structure and the stability of complex isothermal reactors - I. The deficiency zero and deficiency one theorems," *Chemical Engineering Science* 42:2229-2268, 1987:

- **Linkage classes:** the connected pieces of the graph, with arrow directions ignored; \(l\) counts the linkage classes.
- **Rank:** \(s\), the number of linearly independent reaction vectors, each reaction vector being the product complex minus the reactant complex.
- **Deficiency:** \(\delta = n - l - s\), with \(n\) the number of complexes, never negative. Each linkage class has its own deficiency, computed the same way within the class.
- **Weak reversibility:** whenever arrows lead from one complex to another, arrows also lead back.
- **Strong and terminal strong linkage classes:** a strong linkage class is a set of complexes that can all reach one another along the arrows, and a terminal one has no arrow leading out; \(t\) counts the terminal ones.

`pt.graphs.complex_graph()` builds the graph from a Cantera `Solution` or from equations written with `=>` or `<=>`, with `"0"` for the zero complex of a feed or outflow. Third bodies are not species in this graph. Feinberg's network (2.1):

```python
g = pt.graphs.complex_graph(["A1 + A2 <=> A3", "A3 => A4 + A5", "A4 + A5 <=> A6",
                             "2 A1 => A2 + A7", "A2 + A7 <=> A8", "A8 => 2 A1"])
g                                   # <ComplexGraph: 7 complexes, 9 reactions, 8 species>
pt.graphs.linkage_classes(g)        # [['A1 + A2', 'A3', 'A4 + A5', 'A6'], ['2 A1', 'A2 + A7', 'A8']]
pt.graphs.deficiency(g)             # (0, [0, 0])
pt.graphs.weakly_reversible(g)      # False
pt.graphs.terminal_classes(g)       # [['2 A1', 'A2 + A7', 'A8'], ['A4 + A5', 'A6']]
```

`deficiency()` returns the network's deficiency and the deficiency of each linkage class, in the order `linkage_classes()` lists them. These counts are the hypotheses of Feinberg's two theorems:

- **Deficiency Zero Theorem:** for a network of deficiency zero that is not weakly reversible, no kinetics at all admits a steady state with every species present. For network (2.1) above, the theorem rules out such a steady state for any rate constants. For a weakly reversible network of deficiency zero with mass action kinetics, each set of compositions reachable from one another under the stoichiometry holds exactly one such steady state, and that steady state is asymptotically stable.
- **Deficiency One Theorem:** when each linkage class has deficiency at most one, the linkage class deficiencies add up to the network's deficiency, and each linkage class holds a single terminal strong linkage class (\(t = l\)), mass action kinetics admits at most one steady state with every species present in each such set of compositions, and exactly one when the network is weakly reversible.

## Centrality

Centrality measures rank species by their place in the network:

- `pt.graphs.degree(graph)`: edges in and out of each species.
- `pt.graphs.pagerank(graph)`: the PageRank of each species along weighted edges, by power iteration. In a flux graph, PageRank is highest where the element collects.
- `pt.graphs.betweenness(graph)`: the share of fewest-edge paths between other pairs of species that pass through each species (Brandes 2001), unweighted.

In the carbon flux graph, PageRank ranks CO2 first and CO second, the end of the oxidation path. In the hydrogen-oxygen species graph, OH and HO2 tie for the highest betweenness:

```python
pagerank = pt.graphs.pagerank(flux)
sorted(pagerank, key=pagerank.get, reverse=True)[:2]   # ['CO2', 'CO']
```

## Export to Graphviz

`graph.to_dot(threshold)` writes the graph as Graphviz DOT text, with each edge labeled by its weight. Graphviz's `dot` program draws the file: `dot -Tsvg carbon.dot -o carbon.svg`. The carbon flux among five species of the main path:

```python
print(flux.subgraph(["CH4", "CH3", "CH2O", "HCO", "CO"]).to_dot(threshold=1e-6))
```

```text
digraph reactions {
  "CH4" -> "CH3" [label="1.5"];
  "CH3" -> "CH2O" [label="0.115"];
  "CH3" -> "CO" [label="0.0358"];
  "CH2O" -> "HCO" [label="0.716"];
  "CH2O" -> "CO" [label="0.000399"];
  "HCO" -> "CO" [label="0.736"];
}
```

Graphviz draws the DOT text above as Figure 4. On this site, a code block marked `dot` holds DOT text, and the page draws the block in the browser with Graphviz compiled to WebAssembly, so building the docs needs no local Graphviz.

```dot
digraph reactions {
  "CH4" -> "CH3" [label="1.5"];
  "CH3" -> "CH2O" [label="0.115"];
  "CH3" -> "CO" [label="0.0358"];
  "CH2O" -> "HCO" [label="0.716"];
  "CH2O" -> "CO" [label="0.000399"];
  "HCO" -> "CO" [label="0.736"];
}
```

**Figure 4.** Graphviz drawing of the carbon flux among five species of the methane oxidation path, from `to_dot()`. Edge labels are the carbon flux in kmol/m^3/s.
