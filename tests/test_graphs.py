import numpy as np
import pytest

import pantera as pt

H2_O2 = ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2"]


@pytest.fixture
def small():
    # A -> B 0.5, B -> C 0.5, A -> C 0.2, C -> D 1.0
    W = np.zeros((4, 4))
    W[0, 1], W[1, 2], W[0, 2], W[2, 3] = 0.5, 0.5, 0.2, 1.0
    return pt.graphs.Graph("ABCD", W)


def test_searches(small):
    g = pt.graphs
    assert g.strongest_paths(small, ["A"]) == {"A": 1.0, "B": 0.5, "C": 0.25, "D": 0.25}
    assert g.widest_paths(small, ["A"]) == {"A": 1.0, "B": 0.5, "C": 0.5, "D": 0.5}
    assert g.shortest_path(small, "A", "D") == ["A", "C", "D"]
    assert g.shortest_path(small, "D", "A") is None
    assert g.reachable(small, ["A"], 0.3) == ["A", "B", "C", "D"]
    assert g.reachable(small, ["A"], 0.6) == ["A"]


def test_centrality_and_export(small):
    g = pt.graphs
    assert g.betweenness(small) == pytest.approx({"A": 0, "B": 0, "C": 1 / 3, "D": 0})
    assert g.degree(small)["C"] == (2, 1)
    assert sum(g.pagerank(small).values()) == pytest.approx(1.0)
    assert '"C" -> "D" [label="1"];' in small.to_dot()
    assert small.subgraph(["C", "D"]).edges() == [("C", "D", 1.0)]


def test_species_graph():
    gas = pt.subset_mechanism("SanDiego.yaml", H2_O2)
    graph = pt.graphs.species_graph(gas)
    W = graph.weights
    assert W[graph.index("H"), graph.index("OH")] > 0 and W[graph.index("OH"), graph.index("H")] > 0
    assert pt.graphs.degree(graph)["N2"] == (0, 0)
    assert pt.graphs.shortest_path(graph, "H2", "H2O") == ["H2", "H2O"]


def test_state_graphs():
    gas = pt.Solution("gri30.yaml")
    gas.TPX = 1800.0, pt.one_atm, "CH4:1, O2:2, N2:7.52, H:0.01, OH:0.01, CH3:0.01, CO:0.01"
    flux = pt.graphs.flux_graph(gas, "C")
    assert "CO" in flux.names and "H2O" not in flux.names
    assert (flux.weights >= 0).all()
    out = dict((b, w) for a, b, w in flux.edges() if a == "CH4")
    assert max(out, key=out.get) == "CH3"
    r = pt.graphs.drg_graph(gas).weights
    assert r.min() >= 0 and r.max() <= 1 + 1e-12


TOY = """
phases:
- name: toy
  thermo: ideal-gas
  elements: [Ar]
  species: [X, A, B, P]
  kinetics: gas
  state: {T: 1000.0, P: 1 atm, X: {X: 0.3, A: 0.2, B: 0.4, P: 0.1}}
species:
- {name: X, composition: {Ar: 1}, thermo: {model: constant-cp, cp0: 20.8 J/mol/K}}
- {name: A, composition: {Ar: 1}, thermo: {model: constant-cp, cp0: 20.8 J/mol/K}}
- {name: B, composition: {Ar: 1}, thermo: {model: constant-cp, cp0: 20.8 J/mol/K}}
- {name: P, composition: {Ar: 2}, thermo: {model: constant-cp, cp0: 20.8 J/mol/K}}
reactions:
- {equation: X => A, rate-constant: {A: 1.0, b: 0, Ea: 0}}
- {equation: A + B => P, rate-constant: {A: 3.0e3, b: 0, Ea: 0}}
"""


def test_interaction_coefficients():
    """A is made from X and consumed with B: Eq. 1 of Lu and Law against Eq. 4 of Pepiot-Desjardins and Pitsch."""
    gas = pt.Solution(yaml=TOY)
    w1, w2 = gas.net_rates_of_progress
    drg, drgep = pt.graphs.drg_graph(gas), pt.graphs.drgep_graph(gas)
    a, b = gas.species_index("A"), gas.species_index("B")
    assert drg.weights[a, b] == pytest.approx(w2 / (w1 + w2))
    assert drgep.weights[a, b] == pytest.approx(w2 / max(w1, w2))
