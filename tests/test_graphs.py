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


# Feinberg (1987) Section 2 and 6 networks: (equations, n, l, s, deficiency, linkage-class deficiencies, weakly reversible, t)
FEINBERG = {
    "2.1": (["A1 + A2 <=> A3", "A3 => A4 + A5", "A4 + A5 <=> A6", "2 A1 => A2 + A7", "A2 + A7 <=> A8", "A8 => 2 A1"],
            7, 2, 5, 0, [0, 0], False, None),
    "2.6": (["A1 <=> 2 A2", "2 A2 <=> A3", "2 A3 <=> A4", "A1 + A2 <=> A5"], 7, 3, 4, 0, None, True, None),
    "2.7": (["A1 <=> A2 + A3", "A4 => A1", "A4 => A2 + A3"], 3, 1, 2, 0, None, False, None),
    "2.8": (["A1 <=> 2 A2", "2 A2 => A4", "A4 <=> A5 + A6", "2 A2 <=> A3", "2 A1 => A7"], 7, 2, 5, 0, None, False, None),
    "2.13": (["A1 <=> A2", "A2 <=> A3", "A1 + A2 <=> 2 A3"], 5, 2, 2, 1, [0, 0], True, None),
    "2.14": (["2 A1 <=> A3", "A3 <=> 2 A2", "A3 <=> A1 + A2"], 4, 1, 2, 1, None, True, None),
    "2.15": (["3 A1 => A1 + 2 A2", "A1 + 2 A2 => 3 A2", "3 A2 => 2 A1 + A2", "2 A1 + A2 => 3 A1"], 4, 1, 1, 2, None, True, None),
    "2.17": (["A3 + A4 <=> A1", "A1 => A2", "A3 + A4 => A2", "A1 + A2 => A5"], None, None, None, None, None, False, None),
    "2.18": (["A3 + A4 <=> A1", "A2 => A1", "A3 + A4 => A2", "A1 + A2 <=> A5"], None, None, None, None, None, True, None),
    "2.19": (["A1 <=> A2 + A3", "A2 + A3 => A4", "A4 => A5", "A5 <=> 2 A6", "2 A6 => A4", "A4 + A5 => A7"],
             None, 2, None, None, None, False, 2),
    "2.21": (["A1 => A3 + A4", "A3 + A4 <=> A5", "A1 <=> 2 A2", "2 A2 => A6", "A6 <=> 2 A7", "A6 => A8", "A8 => 2 A7"],
             None, 1, None, None, None, False, 2),
    "6.15": (["0 <=> A1", "A1 <=> 2 A1", "A1 + A2 <=> 2 A3", "2 A3 <=> A4", "A4 <=> 2 A5", "A4 <=> A3 + A5",
              "A2 + A3 <=> A6", "A2 + A3 <=> A7", "A6 <=> A7"], 11, 3, 6, 2, [1, 1, 0], True, 3),
    "6.17": (["A1 + A2 => 2 A1", "A1 + A2 => 2 A2"], 3, 1, 1, 1, [1], False, 2),
}


@pytest.mark.parametrize("label", FEINBERG)
def test_feinberg_networks(label):
    equations, n, l, s, delta, deltas, wr, t = FEINBERG[label]
    g = pt.graphs.complex_graph(equations)
    classes = pt.graphs.linkage_classes(g)
    total, per_class = pt.graphs.deficiency(g)
    rank = len(g.names) - len(classes) - total
    for expected, got in [(n, len(g.names)), (l, len(classes)), (s, rank), (delta, total), (deltas, per_class),
                          (t, len(pt.graphs.terminal_classes(g)))]:
        assert expected is None or got == expected
    assert pt.graphs.weakly_reversible(g) == wr


def test_strong_classes_2_19():
    g = pt.graphs.complex_graph(FEINBERG["2.19"][0])
    classes = sorted(sorted(c) for c in pt.graphs.strong_classes(g))
    assert classes == sorted(sorted(c) for c in [["A1", "A2 + A3"], ["A4", "A5", "2 A6"], ["A4 + A5"], ["A7"]])
    assert sorted(sorted(c) for c in pt.graphs.terminal_classes(g)) == [["2 A6", "A4", "A5"], ["A7"]]


def test_complex_graph_from_solution():
    gas = pt.subset_mechanism("SanDiego.yaml", H2_O2)
    g = pt.graphs.complex_graph(gas)
    assert "2 OH" in g.names and "O2 + H" in g.names and "M" not in g.species
    assert len(g.names) == 31 and len(pt.graphs.linkage_classes(g)) == 12
    assert pt.graphs.deficiency(g) == (13, [0] * 12) and pt.graphs.weakly_reversible(g)


def test_branching_lump_and_strongest_path(small):
    g = pt.graphs
    b = g.branching(small)
    assert b.weights[0].sum() == pytest.approx(1.0) and b.weights[0, 1] == pytest.approx(0.5 / 0.7)
    assert g.strongest_path(small, "A", "D") == ["A", "B", "C", "D"]
    assert g.strongest_path(small, "D", "A") is None
    lumped = g.lump(small, {"AB": ["A", "B"], "CD": ["C", "D"]})
    assert lumped.edges() == [("AB", "CD", pytest.approx(0.7))]
    assert "penwidth=5.00" in small.to_dot(max_width=5)


def test_integrated_flux_graph():
    gas = pt.Solution("gri30.yaml")
    gas.TPX = 1500.0, pt.one_atm, "CH4:1, O2:2, N2:7.52"
    one = pt.graphs.flux_graph(gas, "C")
    twice = pt.graphs.integrated_flux_graph(gas, [gas.state, gas.state], "C", [0.25, 0.75])
    a, b, w = one.edges()[0]
    assert twice.weights[twice.index(a), twice.index(b)] == pytest.approx(w)


def test_flux_graph_conserves_element():
    gas = pt.Solution("gri30.yaml")
    gas.TPX = 1500.0, pt.one_atm, "CH4:1, O2:2, N2:7.52"
    net = pt.ReactorNet([pt.IdealGasConstPressureReactor(gas, clone=False)])
    net.advance(2e-4)
    flux = pt.graphs.flux_graph(gas, "C")
    balance = flux.weights.sum(axis=0) - flux.weights.sum(axis=1)
    for s in flux.names:
        expected = gas.net_production_rates[gas.species_index(s)] * gas.n_atoms(s, "C")
        assert balance[flux.index(s)] == pytest.approx(expected, abs=1e-12)
