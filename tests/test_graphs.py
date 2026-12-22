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
