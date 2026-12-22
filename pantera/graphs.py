"""
Graphs of reaction networks: build them from a mechanism or a gas state, then search and rank species.
DRG is Directed Relation Graph; DRGEP is Directed Relation Graph with Error Propagation.
"""

import heapq

import cantera as ct
import numpy as np

__all__ = [
    "Graph", "species_graph", "element_transfers", "flux_graph", "integrated_flux_graph", "drg_graph", "drgep_graph",
    "branching", "lump", "reachable", "strongest_paths", "strongest_path", "widest_paths", "shortest_path",
    "degree", "pagerank", "betweenness",
    "ComplexGraph", "complex_graph", "linkage_classes", "strong_classes", "terminal_classes",
    "weakly_reversible", "deficiency",
]


class Graph:
    """Directed, weighted species graph: ``weights[i, j]`` is the edge from i to j, 0 for none."""

    def __init__(self, names, weights):
        self.names = list(names)
        self.weights = np.asarray(weights, dtype=float)
        if self.weights.shape != (len(self.names), len(self.names)):
            raise ValueError("weights must be a square array with one row per name")

    def __repr__(self):
        return f"<Graph: {len(self.names)} species, {np.count_nonzero(self.weights)} edges>"

    def index(self, name):
        return self.names.index(name)

    def edges(self, threshold=0.0):
        """``(source, target, weight)`` for each edge above ``threshold``."""
        return [(self.names[i], self.names[j], float(self.weights[i, j]))
                for i, j in np.argwhere(self.weights > threshold)]

    def subgraph(self, names):
        """The graph restricted to ``names``, in that order."""
        idx = [self.index(n) for n in names]
        return Graph(names, self.weights[np.ix_(idx, idx)])

    def to_dot(self, threshold=0.0, digits=3, max_width=None):
        """Graphviz DOT text for the edges above ``threshold``; ``max_width`` scales line width with weight."""
        edges = self.edges(threshold)
        top = max((w for _, _, w in edges), default=1.0)
        lines = ["digraph reactions {"]
        for a, b, w in edges:
            width = f", penwidth={1 + (max_width - 1) * w / top:.2f}" if max_width else ""
            lines.append(f'  "{a}" -> "{b}" [label="{w:.{digits}g}"{width}];')
        return "\n".join(lines + ["}"])


def species_graph(gas):
    """Reactant -> product edges (both ways if reversible), weighted by reaction count; no third bodies."""
    R = gas.reactant_stoich_coeffs > 0
    P = gas.product_stoich_coeffs > 0
    rev = np.array([r.reversible for r in gas.reactions()])
    W = R.astype(int) @ P.T + P[:, rev].astype(int) @ R[:, rev].T
    np.fill_diagonal(W, 0)
    return Graph(gas.species_names, W)


def element_transfers(gas, element):
    """``(reaction, reactant, product, atoms)`` arrays: atoms of ``element`` that each reaction, run forward,
    moves from each reactant to each product. Each reactant's atoms go first to the product closest
    to it in composition (fewest atoms of any element gained or lost), so every atom is accounted for."""
    composition = np.array([[gas.n_atoms(s, e) for e in gas.element_names] for s in gas.species_names])
    k = gas.element_index(element)
    out = []
    for i, (R, P) in enumerate(zip(gas.reactant_stoich_coeffs.T, gas.product_stoich_coeffs.T)):
        left = {a: R[a] * composition[a, k] for a in np.flatnonzero(R) if composition[a, k]}
        right = {b: P[b] * composition[b, k] for b in np.flatnonzero(P) if composition[b, k]}
        pairs = sorted((np.abs(composition[a] - composition[b]).sum(), a, b) for a in left for b in right)
        for _, a, b in pairs:
            n = min(left[a], right[b])
            if n > 0:
                out.append((i, a, b, n))
                left[a] -= n
                right[b] -= n
    return tuple(np.array(x) for x in zip(*out)) if out else tuple(np.zeros(0, int) for _ in range(4))


def flux_graph(gas, element, transfers=None):
    """Net flux of ``element`` [kmol/m^3/s] between the species that contain it, from net rates of progress;
    pass element_transfers() as ``transfers`` to reuse it across states."""
    i, a, b, n = transfers if transfers is not None else element_transfers(gas, element)
    rate = gas.net_rates_of_progress[i] * n
    F = np.zeros((gas.n_species, gas.n_species))
    np.add.at(F, (a, b), np.maximum(rate, 0.0))
    np.add.at(F, (b, a), np.maximum(-rate, 0.0))
    np.fill_diagonal(F, 0.0)
    keep = [s for s in range(gas.n_species) if gas.n_atoms(gas.species_names[s], element)]
    net = np.maximum(F - F.T, 0.0)[np.ix_(keep, keep)]
    return Graph([gas.species_names[s] for s in keep], net)


def integrated_flux_graph(gas, states, element, weights):
    """Sum of flux_graph() over ``states``, each weighted by ``weights`` (a time step or grid spacing)."""
    transfers = element_transfers(gas, element)
    total = None
    for state, w in zip(states, weights):
        gas.state = state
        graph = flux_graph(gas, element, transfers)
        total = w * graph.weights if total is None else total + w * graph.weights
    return Graph(graph.names, total)


def branching(graph):
    """Each edge over the total weight leaving its source: the fraction of the flux out of A that goes to B."""
    out = graph.weights.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        return Graph(graph.names, np.where(out > 0, graph.weights / out, 0.0))


def lump(graph, groups):
    """Graph over ``groups`` ({group name: species}), each edge the sum of edges between members of two
    groups; edges within a group and species in no group are dropped."""
    names = list(groups)
    member = {s: g for g, species in groups.items() for s in species}
    W = np.zeros((len(names), len(names)))
    for a, b, w in graph.edges():
        if a in member and b in member and member[a] != member[b]:
            W[names.index(member[a]), names.index(member[b])] += w
    return Graph(names, W)


def drg_graph(gas):
    """Directed Relation Graph (DRG) coefficients r[A, B] at the current state (Lu and Law 2005, Eq. 4)."""
    nu = gas.product_stoich_coeffs - gas.reactant_stoich_coeffs
    # involved[B, i] is True when reaction i has B as a reactant or product
    involved = (gas.product_stoich_coeffs + gas.reactant_stoich_coeffs) > 0
    contrib = np.abs(nu * gas.net_rates_of_progress)
    total = contrib.sum(axis=1)[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(total > 0, (contrib @ involved.T) / total, 0.0)
    np.fill_diagonal(r, 0.0)
    return Graph(gas.species_names, r)


def drgep_graph(gas):
    """Directed Relation Graph with Error Propagation (DRGEP) coefficients r[A, B] at the current state
    (Pepiot-Desjardins and Pitsch 2008, Eq. 4)."""
    nuw = (gas.product_stoich_coeffs - gas.reactant_stoich_coeffs) * gas.net_rates_of_progress
    involved = (gas.product_stoich_coeffs + gas.reactant_stoich_coeffs) > 0
    scale = np.maximum(np.maximum(nuw, 0).sum(axis=1), np.maximum(-nuw, 0).sum(axis=1))[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(scale > 0, np.abs(nuw @ involved.T) / scale, 0.0)
    np.fill_diagonal(r, 0.0)
    return Graph(gas.species_names, r)


def reachable(graph, sources, threshold=0.0):
    """Species reachable from ``sources`` along edges >= ``threshold``, sources included."""
    seen, stack = set(), [graph.index(s) for s in sources]
    while stack:
        a = stack.pop()
        if a not in seen:
            seen.add(a)
            stack.extend(np.flatnonzero(graph.weights[a] >= threshold))
    return [graph.names[k] for k in sorted(seen)]


def strongest_paths(graph, sources):
    """Largest product of edge weights on any path from ``sources``: the Directed Relation Graph with
    Error Propagation (DRGEP) coefficient R on a drgep_graph()."""
    best = np.zeros(len(graph.names))
    heap = [(-1.0, graph.index(s)) for s in sources]
    while heap:
        neg, a = heapq.heappop(heap)
        if -neg <= best[a]:
            continue
        best[a] = -neg
        for b in np.flatnonzero(graph.weights[a]):
            strength = -neg * graph.weights[a, b]
            if strength > best[b]:
                heapq.heappush(heap, (-strength, b))
    return dict(zip(graph.names, best.tolist()))


def strongest_path(graph, source, target):
    """Path from ``source`` to ``target`` with the largest product of edge weights, as names, or None."""
    best, parent = {}, {}
    heap = [(-1.0, graph.index(source), None)]
    while heap:
        neg, a, p = heapq.heappop(heap)
        if a in best:
            continue
        best[a], parent[a] = -neg, p
        for b in np.flatnonzero(graph.weights[a]):
            if b not in best:
                heapq.heappush(heap, (neg * graph.weights[a, b], b, a))
    goal = graph.index(target)
    if goal not in best:
        return None
    path = [goal]
    while parent[path[-1]] is not None:
        path.append(parent[path[-1]])
    return [graph.names[k] for k in reversed(path)]


def widest_paths(graph, sources):
    """Largest weakest-edge weight on any path from ``sources``: the Directed Relation Graph (DRG)
    path coefficient."""
    best = np.zeros(len(graph.names))
    heap = [(-1.0, graph.index(s)) for s in sources]
    while heap:
        neg, a = heapq.heappop(heap)
        if -neg <= best[a]:
            continue
        best[a] = -neg
        for b in np.flatnonzero(graph.weights[a]):
            width = min(-neg, graph.weights[a, b])
            if width > best[b]:
                heapq.heappush(heap, (-width, b))
    return dict(zip(graph.names, best.tolist()))


def shortest_path(graph, source, target):
    """Fewest-edge path from ``source`` to ``target`` as names, or None."""
    start, goal = graph.index(source), graph.index(target)
    parent, frontier = {start: None}, [start]
    while frontier and goal not in parent:
        nxt = []
        for a in frontier:
            for b in np.flatnonzero(graph.weights[a]):
                if b not in parent:
                    parent[b] = a
                    nxt.append(b)
        frontier = nxt
    if goal not in parent:
        return None
    path = [goal]
    while parent[path[-1]] is not None:
        path.append(parent[path[-1]])
    return [graph.names[k] for k in reversed(path)]


def degree(graph):
    """``{name: (in, out)}`` edge counts."""
    A = graph.weights > 0
    return {n: (int(i), int(o)) for n, i, o in zip(graph.names, A.sum(axis=0), A.sum(axis=1))}


def pagerank(graph, damping=0.85, tol=1e-10):
    """Weighted PageRank by power iteration."""
    n = len(graph.names)
    out = graph.weights.sum(axis=1)
    M = np.where(out[:, None] > 0, graph.weights / np.where(out > 0, out, 1)[:, None], 1.0 / n)
    p = np.full(n, 1.0 / n)
    while True:
        p_next = (1 - damping) / n + damping * (p @ M)
        if np.abs(p_next - p).sum() < tol:
            return dict(zip(graph.names, p_next.tolist()))
        p = p_next


def betweenness(graph):
    """Unweighted betweenness centrality (Brandes 2001), normalized."""
    n = len(graph.names)
    adjacent = [np.flatnonzero(row) for row in graph.weights > 0]
    score = np.zeros(n)
    for s in range(n):
        order, preds = [], [[] for _ in range(n)]
        paths, dist = np.zeros(n), np.full(n, -1)
        paths[s], dist[s] = 1, 0
        queue = [s]
        for a in queue:
            order.append(a)
            for b in adjacent[a]:
                if dist[b] < 0:
                    dist[b] = dist[a] + 1
                    queue.append(b)
                if dist[b] == dist[a] + 1:
                    paths[b] += paths[a]
                    preds[b].append(a)
        dep = np.zeros(n)
        for b in reversed(order):
            for a in preds[b]:
                dep[a] += paths[a] / paths[b] * (1 + dep[b])
            if b != s:
                score[b] += dep[b]
    if n > 2:
        score /= (n - 1) * (n - 2)
    return dict(zip(graph.names, score.tolist()))


class ComplexGraph(Graph):
    """Graph over complexes (reaction sides); ``vectors[i]`` is complex i's stoichiometry over ``species``."""

    def __init__(self, names, weights, species, vectors):
        super().__init__(names, weights)
        self.species = list(species)
        self.vectors = np.asarray(vectors, dtype=float)

    def __repr__(self):
        return (f"<ComplexGraph: {len(self.names)} complexes, {int(self.weights.sum())} reactions, "
                f"{len(self.species)} species>")


def _side(text):
    """``{species: coefficient}`` for one side of an equation such as ``"2 A1 + A2"``; ``"0"`` is empty."""
    side = {}
    for term in text.split("+"):
        term = term.strip()
        if term == "0":
            continue
        coeff, _, name = term.rpartition(" ")
        side[name] = side.get(name, 0.0) + float(coeff or 1)
    return side


def complex_graph(network):
    """
    Complex graph (Feinberg 1987) of a Solution, or of equations such as ``"A1 + A2 <=> A3"``
    with ``=>`` or ``<=>`` and ``"0"`` for the zero complex. Third bodies are not species here.
    """
    if isinstance(network, ct.Kinetics):
        species = network.species_names
        reactions = [(r.reactants, r.products, r.reversible) for r in network.reactions()]
    else:
        reactions = []
        for eq in network:
            left, arrow, right = eq.partition("<=>") if "<=>" in eq else eq.partition("=>")
            reactions.append((_side(left), _side(right), arrow == "<=>"))
        species = sorted({s for r, p, _ in reactions for s in (*r, *p)})
    k = {s: i for i, s in enumerate(species)}
    names, vectors, edges = [], [], []

    def node(side):
        v = np.zeros(len(species))
        for s, c in side.items():
            v[k[s]] = c
        name = " + ".join((f"{c:g} " if c != 1 else "") + s for s, c in sorted(side.items(), key=lambda x: k[x[0]])) or "0"
        if name not in names:
            names.append(name)
            vectors.append(v)
        return names.index(name)

    for reactants, products, reversible in reactions:
        i, j = node(reactants), node(products)
        edges += [(i, j), (j, i)] if reversible else [(i, j)]
    # shortcut: dense weights, fine up to a few thousand complexes
    W = np.zeros((len(names), len(names)))
    for i, j in edges:
        W[i, j] += 1
    return ComplexGraph(names, W, species, vectors)


def linkage_classes(graph):
    """Connected pieces of the graph with edge directions ignored, as lists of names."""
    linked = (graph.weights + graph.weights.T) > 0
    unseen, classes = set(range(len(graph.names))), []
    while unseen:
        stack, piece = [min(unseen)], set()
        while stack:
            a = stack.pop()
            if a not in piece:
                piece.add(a)
                stack.extend(np.flatnonzero(linked[a]))
        unseen -= piece
        classes.append([graph.names[a] for a in sorted(piece)])
    return classes


def strong_classes(graph):
    """Strongly connected components (Kosaraju), as lists of names."""
    adjacent = graph.weights > 0
    n, order, seen = len(graph.names), [], set()
    for start in range(n):
        if start in seen:
            continue
        seen.add(start)
        stack = [(start, iter(np.flatnonzero(adjacent[start])))]
        while stack:
            a, children = stack[-1]
            b = next((b for b in children if b not in seen), None)
            if b is None:
                order.append(a)
                stack.pop()
            else:
                seen.add(b)
                stack.append((b, iter(np.flatnonzero(adjacent[b]))))
    assigned, classes = set(), []
    for start in reversed(order):
        if start in assigned:
            continue
        stack, piece = [start], set()
        while stack:
            a = stack.pop()
            if a not in assigned:
                assigned.add(a)
                piece.add(a)
                stack.extend(np.flatnonzero(adjacent[:, a]))
        classes.append([graph.names[a] for a in sorted(piece)])
    return classes


def terminal_classes(graph):
    """Strong classes with no edge leaving the class."""
    terminal = []
    for c in strong_classes(graph):
        idx = [graph.index(n) for n in c]
        outside = np.delete(graph.weights[idx], idx, axis=1)
        if not outside.any():
            terminal.append(c)
    return terminal


def weakly_reversible(graph):
    """True when every linkage class is a strong class (Feinberg 1987, Section 2.8)."""
    return len(strong_classes(graph)) == len(linkage_classes(graph))


def deficiency(graph):
    """
    Deficiency n - l - s of a ComplexGraph, and the deficiency of each linkage class
    (Feinberg 1987, Eqs. 2.12 and 2.16), in the order of linkage_classes().
    """

    def rank(idx):
        idx = set(idx)
        rows = [graph.vectors[j] - graph.vectors[i] for i, j in np.argwhere(graph.weights > 0)
                if i in idx and j in idx]
        return int(np.linalg.matrix_rank(np.array(rows))) if rows else 0

    classes = [[graph.index(n) for n in c] for c in linkage_classes(graph)]
    total = len(graph.names) - len(classes) - rank(range(len(graph.names)))
    return total, [len(c) - 1 - rank(c) for c in classes]

