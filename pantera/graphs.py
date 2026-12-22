"""
Graphs of reaction networks: species graphs from a mechanism, flux and
directed-relation graphs from a gas state, path searches, and centrality.
NumPy only.
"""

import heapq

import cantera as ct
import numpy as np

__all__ = [
    "Graph", "species_graph", "flux_graph", "drg_graph", "drgep_graph",
    "reachable", "strongest_paths", "widest_paths", "shortest_path",
    "degree", "pagerank", "betweenness",
]


class Graph:
    """Directed, weighted graph over species: ``weights[i, j]`` is the edge from species i to j, 0 for none."""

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
        """List of ``(source, target, weight)`` for every edge with weight above ``threshold``."""
        return [(self.names[i], self.names[j], float(self.weights[i, j]))
                for i, j in np.argwhere(self.weights > threshold)]

    def subgraph(self, names):
        """The graph restricted to ``names``, in that order."""
        idx = [self.index(n) for n in names]
        return Graph(names, self.weights[np.ix_(idx, idx)])

    def to_dot(self, threshold=0.0):
        """Graphviz DOT text for every edge with weight above ``threshold``."""
        lines = ["digraph reactions {"]
        lines += [f'  "{a}" -> "{b}" [label="{w:.3g}"];' for a, b, w in self.edges(threshold)]
        return "\n".join(lines + ["}"])


def species_graph(gas):
    """
    Edge A -> B for each reaction with A as a reactant and B as a product, and B -> A
    when the reaction is reversible; the weight counts the reactions. Third bodies are not species here.
    """
    R = gas.reactant_stoich_coeffs > 0
    P = gas.product_stoich_coeffs > 0
    rev = np.array([r.reversible for r in gas.reactions()])
    W = R.astype(int) @ P.T + P[:, rev].astype(int) @ R[:, rev].T
    np.fill_diagonal(W, 0)
    return Graph(gas.species_names, W)


def flux_graph(gas, element):
    """
    Net flux of ``element`` [kmol/m^3/s] between species at the gas's current state,
    from Cantera's ReactionPathDiagram. Only species that contain ``element`` appear.
    """
    diagram = ct.ReactionPathDiagram(gas, element)
    diagram.threshold = 0.0
    lines = [line for line in diagram.get_data().splitlines() if line.strip()]
    names = lines[0].split()
    W = np.zeros((len(names), len(names)))
    for line in lines[1:]:
        a, b, forward, reverse = line.split()
        net = float(forward) + float(reverse)
        i, j = names.index(a), names.index(b)
        if net > 0:
            W[i, j] += net
        else:
            W[j, i] -= net
    return Graph(names, W)


def drg_graph(gas):
    """
    Directed relation graph at the gas's current state: r[A, B], the share of A's
    production and consumption that involves B (Lu and Law 2005, Eq. 4).
    """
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
    """
    Direct interaction coefficients of DRGEP at the gas's current state: r[A, B], the net
    contribution of reactions involving B to A's source term over the larger of A's
    production and consumption (Pepiot-Desjardins and Pitsch 2008, Eqs. 4-6).
    """
    nuw = (gas.product_stoich_coeffs - gas.reactant_stoich_coeffs) * gas.net_rates_of_progress
    involved = (gas.product_stoich_coeffs + gas.reactant_stoich_coeffs) > 0
    scale = np.maximum(np.maximum(nuw, 0).sum(axis=1), np.maximum(-nuw, 0).sum(axis=1))[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(scale > 0, np.abs(nuw @ involved.T) / scale, 0.0)
    np.fill_diagonal(r, 0.0)
    return Graph(gas.species_names, r)


def reachable(graph, sources, threshold=0.0):
    """Names of every species reachable from ``sources`` along edges at or above ``threshold``, sources included."""
    seen, stack = set(), [graph.index(s) for s in sources]
    while stack:
        a = stack.pop()
        if a not in seen:
            seen.add(a)
            stack.extend(np.flatnonzero(graph.weights[a] >= threshold))
    return [graph.names[k] for k in sorted(seen)]


def strongest_paths(graph, sources):
    """
    For each species, the largest product of edge weights along any path from ``sources``
    (1 for a source), by a Dijkstra-style search. On a drgep_graph() this is the DRGEP
    coefficient R (Pepiot-Desjardins and Pitsch 2008, Eqs. 14-15). Weights must lie in [0, 1].
    """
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


def widest_paths(graph, sources):
    """
    For each species, the largest weakest-edge weight along any path from ``sources``
    (1 for a source): the bottleneck path search. On a DRG this is the threshold above which
    the DRG search drops the species (Pepiot-Desjardins and Pitsch 2008, Eqs. 12-13).
    """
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
    """Fewest-edge path from ``source`` to ``target`` as a list of names, or None, by breadth-first search."""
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
    """Number of edges into and out of each species, as ``{name: (in, out)}``."""
    A = graph.weights > 0
    return {n: (int(i), int(o)) for n, i, o in zip(graph.names, A.sum(axis=0), A.sum(axis=1))}


def pagerank(graph, damping=0.85, tol=1e-10):
    """PageRank of each species along weighted edges, by power iteration; a species with no out-edges links to all."""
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
    """Share of fewest-edge paths between other species pairs that pass through each species (Brandes 2001), unweighted."""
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
