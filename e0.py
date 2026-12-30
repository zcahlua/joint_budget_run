"""E0. Graph construction, anonymous views and replayable finite certificates."""
from collections import Counter
from itertools import groupby

from e0_gcn import check_gcn, first_s
from e0_tree import check_tree


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _positive(h):
    require(type(h) is int and h >= 1, "h must be a positive integer")


def _edge(adj, u, v):
    require(u != v and v not in adj[u] and u not in adj[v], "non-simple edge")
    adj[u].add(v)
    adj[v].add(u)


def _validate(adj):
    seen = {0}
    work = [0]
    for v in work:
        for u in adj[v]:
            require(v in adj[u] and v != u, "invalid undirected graph")
            if u not in seen:
                seen.add(u)
                work.append(u)
    require(len(seen) == len(adj), "disconnected graph")
    return [sorted(row) for row in adj]


def _tree(h):
    _positive(h)
    word = "232323232343424"
    spine = list(range(-15 * h, 15 * h + 17))
    adj = [set() for _ in spine]
    for i in range(1, len(spine)):
        _edge(adj, i-1, i)
    leaves = [[] for _ in spine]
    for i, pos in enumerate(spine):
        d = int(word[pos % len(word)])
        while len(adj[i]) < d:
            u = len(adj)
            adj.append(set())
            _edge(adj, i, u)
            leaves[i].append(u)
        require(len(adj[i]) == d, "spine degree")
    require(len(adj) == 54*h + 32, "tree size")
    require(sum(map(len, adj)) == 2*(len(adj)-1), "tree edge count")
    return _validate(adj), spine, leaves


def _lift(tree):
    graph, starts, owner = [], [], []
    for i, row in enumerate(tree):
        starts.append(len(graph))
        size = 14*len(row)
        graph.extend(set() for _ in range(size))
        owner.extend([i]*size)
    starts.append(len(graph))
    for i, row in enumerate(tree):
        start, size, k = starts[i], starts[i+1]-starts[i], 11+len(row)
        for u in range(size):
            for t in range(1, k//2+1):
                _edge(graph, start+u, start+(u+t) % size)
            if k % 2 and u < size//2:
                _edge(graph, start+u, start+u+size//2)
        for j in row:
            if j > i:
                for t in range(168):
                    _edge(graph, start+t//(12//len(row)), starts[j]+t % (14*len(tree[j])))
    profile = []
    for i, row in enumerate(tree):
        expected = {j: 12//len(row) for j in row}
        expected[i] = 11+len(row)
        for v in range(starts[i], starts[i+1]):
            counts = Counter(owner[u] for u in graph[v])
            require(counts == expected and len(graph[v]) == 23+len(row),
                    "physical cluster degree or biregularity")
        profile.append([[j, counts[j]] for j in sorted(counts)])
    return _validate(graph), starts, owner, profile


def lift_graph(h: int) -> list[list[int]]:
    """Construct the undirected, zero-based unweighted H_h without loops."""
    return _lift(_tree(h)[0])[0]


def _relabel(keys):
    lookup = {}
    return [lookup.setdefault(key, len(lookup)) for key in keys]


def _step(adj, old):
    return _relabel((old[v], tuple(sorted(old[u] for u in row)))
                    for v, row in enumerate(adj))


def wl(adj, depth, initial=None):
    old = [0]*len(adj) if initial is None else _relabel(initial)
    result = [old]
    for _ in range(depth):
        old = _step(adj, old)
        result.append(old)
    return result


def lookup(colors, roles):
    require(len(colors) == len(roles), "missing vertex assignment")
    table = [-1]*(max(colors)+1)
    for color, role in zip(colors, roles):
        require(role >= 0 and table[color] in (-1, role), "one view assigned two roles")
        table[color] = role
    require(-1 not in table and len(set(table)) <= 5, "incomplete or excessive roles")
    return table


def _compare_views(tree_views, graph, owner):
    # WL receives only the physical graph. The owner map is used after each step.
    depth = len(tree_views)-1
    old = [0]*len(graph)
    degree_start = _relabel(map(len, graph))
    exact, radicals = first_s(graph, _relabel)
    counts, selected = [], {}
    for step, base in enumerate(tree_views):
        if step:
            old = _step(graph, old)
        require(old == [base[c] for c in owner], "lift/base partition mismatch")
        counts.append(max(old)+1)
        if step in (0, 1, 2, depth-1, depth):
            selected[str(step)] = [[c, sum(1 for _ in block)] for c, block in groupby(old)]
        if step >= 1:
            require(old == degree_start, "degree-start view mismatch")
            if step < depth:
                degree_start = _step(graph, degree_start)
        if step >= 2:
            require(old == exact, "exact S view mismatch")
            if step < depth:
                # Scale each old-color basis vector by sqrt(loop degree). S then
                # yields integer counts after root rescaling and self subtraction.
                exact = _step(graph, exact)
    return {"physical_WL_rle": selected, "class_counts": counts,
            "base_equivalence_rounds": [0, depth], "degree_start_shift_rounds": [0, depth-1],
            "exact_S_shift_rounds": [1, depth-1], "first_S_exact_profiles": radicals}


def run(h: int) -> dict:
    """No files or subprocesses. Fail closed on every inconsistent certificate."""
    tree, spine, leaves = _tree(h)
    depth = 15*h+3
    views = wl(tree, depth)
    graph, starts, owner, profile = _lift(tree)
    require(len(graph) == 28*(54*h+31), "lift size")
    side = [v % 2 for v in range(len(spine))]
    for v, row in enumerate(leaves):
        side.extend([1-side[v]]*len(row))
    require(all(side[v] != side[u] for v, row in enumerate(tree) for u in row), "tree sides")
    a, b = [leaves[spine.index(i)][0] for i in (1, 16)]
    first_side = next((i for i, c in enumerate(views)
                       if len(set(zip(c, side))) == len(set(c))), None)
    first_split = next((i for i, c in enumerate(views) if c[a] != c[b]), None)
    require(first_side == first_split == depth, "side or leaf separation round")
    require(views[depth-2][spine.index(1)] == views[depth-2][spine.index(16)],
            "early spine split")
    structure = _compare_views(views, graph, owner)
    gcn = check_gcn(tree, spine, leaves, graph, owner, starts, views, side, lookup, require)
    tcert = check_tree(h, tree, spine, leaves, views, side, wl, lookup, require)
    return {
        "status": "PASS", "h": h,
        "scope": "physical graph replay, explicit heads and finite checks under the stated reductions",
        "independent_full_search": False,
        "checks": {"T_vertices": len(tree), "H_vertices": len(graph),
                   "D_first_side": first_side, "D_first_leaf_split": first_split,
                   "H_constructions": len(gcn["constructions"]),
                   "C_examples": len(tcert["examples"]), "isolated_roots": len(tcert["roots"]),
                   "packing_lower": tcert["marking"]["packing_lower"],
                   "same_mark_upper": len(tcert["marking"]["marked"])},
        "T": {"adjacency": tree, "signed_spine_positions": spine, "leaf_ids": leaves,
              "WL": views, "bipartition": side, "leaf_pair": [a, b], **tcert},
        "H": {"cluster_offsets": starts, "per_vertex_cluster_counts": profile,
              "edges": sum(map(len, graph))//2,
              "adjacency": graph, **structure, **gcn},
    }
