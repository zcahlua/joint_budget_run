"""Physical GCN rows, conservative radical bounds and local exclusion witnesses."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import isqrt, prod

SCALE = 10**20


@lru_cache(maxsize=128)
def _radicand(n):
    # 1/sqrt(n) = sqrt(k)/d, k square-free.
    for a in range(isqrt(n), 0, -1):
        if n % (a*a) == 0:
            return n//(a*a), n//a


def first_s(graph, relabel):
    """Exact S 1, including self, in a square-free radical basis."""
    deg = [1+len(row) for row in graph]
    keys = []
    for v, row in enumerate(graph):
        coef = Counter()
        for n, count in Counter(deg[v]*deg[u] for u in [v]+row).items():
            k, d = _radicand(n)
            coef[k] += F(count, d)
        keys.append(tuple(sorted(coef.items())))
    colors = relabel(keys)
    return colors, [[[k, str(x)] for k, x in key] for key in dict.fromkeys(keys)]


@lru_cache(maxsize=128)
def _weight(n):
    lo = isqrt(SCALE*SCALE//n)
    return lo, lo + int(lo*lo*n != SCALE*SCALE)


def _bound(terms):
    # Enclose sum(a/sqrt(n)) by outward rounding after summing rational terms.
    lo, hi = F(0), F(0)
    for n, a in terms:
        l, u = _weight(n)
        lo += a*(l if a >= 0 else u)
        hi += a*(u if a >= 0 else l)
    return [lo//1, -((-hi)//1)]


@lru_cache(maxsize=128)
def _f(r, n):
    if n == 0:
        return F(0)  # exact coordinate in a continuous message
    return 1/sum(r**i for i in range(n))


def _profile(graph, roles):
    deg = [len(row)+1 for row in graph]
    profiles, row_ids = {}, []
    for v, row in enumerate(graph):
        counts = Counter((deg[v]*deg[u], roles[u]) for u in row)
        key = (deg[v], tuple(sorted((p, c, w) for (p, c), w in counts.items())))
        row_ids.append(profiles.setdefault(key, len(profiles)))
    return [[d, [list(group) for group in groups]] for d, groups in profiles], row_ids


def _positive(profiles, levels, rho, width, bits, require):
    continuous = bits is None
    require(all(len(row) == 6 and all(n in (0, 1) if continuous else n >= 1 for n in row)
                for row in levels), "malformed level table")
    require(max(sum(n != 1 for n in row) for row in levels) == width, "width")
    words = None if continuous else max(prod(row) for row in levels)
    require(continuous or (words-1).bit_length() == bits, "bits")
    theta, r = 50*rho/(1-rho), (1+rho)/(1-rho)
    margins = []
    for d, groups in profiles:
        axes = []
        for j in range(6):
            # theta * full physical S row minus uncertainty on non-self entries.
            terms = [(d*d, theta)]
            terms.extend((p, w*(theta-_f(r, levels[c][j]))) for p, c, w in groups)
            m = _bound(terms)
            require(m[0] >= 0, "negative or unresolved physical H margin: %s" % (m,))
            axes.append(m)
        margins.append(axes)
    return {"rho": str(rho), "r": str(r), "theta": str(theta), "levels": levels,
            "width": width, "bits": bits, "max_words": words, "margins": margins,
            "minimum_margin_lower": min(m[0] for row in margins for m in row)}


def _triples():
    triples = [frozenset(t) for t in combinations(range(6), 3)]
    costs = {triples[0]: 0}
    history = []
    for _ in range(15):
        costs = {b: min(k + len(a & b) for a, k in costs.items()) for b in triples}
        history.append(costs[triples[0]])
    return history


def _local(tree, spine, leaves, graph, starts, owner, rho, require):
    # The row is independently reconstructed from a physical receiver. Every
    # member of its cluster has the same counts, verified in the graph builder.
    theta, r = 50*rho/(1-rho), (1+rho)/(1-rho)
    q = _f(r, 2)
    deg = [len(row)+1 for row in graph]
    profiles = []
    for i in range(len(tree)):
        v = starts[i]
        profiles.append(Counter((owner[u], deg[v]*deg[u]) for u in graph[v]))

    def violation(i, z):
        d = deg[starts[i]]
        terms = [(d*d, -theta*d)]
        terms.extend((p, d*count*(z.get(u, 0)-theta))
                     for (u, p), count in profiles[i].items())
        bound = _bound(terms)
        require(bound[0] > 0, "local violation not strictly positive")
        return bound

    omitted, rigidity = [], []
    for i, row in enumerate(tree):
        omitted.append(violation(i, {u: 1 for u in [i]+row}))
        # G = theta(1+I+B)-I-qB. For three-bit rigidity it suffices
        # that 4G < (1-q)B and G < (1-q)a on every outgoing edge.
        d = deg[starts[i]]
        g = [(d*d, d*theta)] + [
            (p, d*cnt*(theta-(1 if u == i else q))) for (u, p), cnt in profiles[i].items()]
        external = [(u, p, cnt*d*(1-q)) for (u, p), cnt in profiles[i].items() if u != i]
        lower = _bound(g)
        total = _bound([(p, w) for _, p, w in external]+[(p, -4*w) for p, w in g])
        edges = [_bound([(p, w)]+[(p2, -w2) for p2, w2 in g]) for _, p, w in external]
        require(min(b[0] for b in [lower, total]+edges) > 0, "three-bit rigidity slack")
        rigidity.append([lower, total, min(edges)])
    # Enumerate all sorted six-axis allocations per role at <= 4 bits,
    # including alternatives with fewer than three active coordinates.
    def patterns(budget, left, minimum):
        if left == 0:
            yield ()
        else:
            for n in range(minimum, budget+1):
                if n**left > budget:
                    break
                for tail in patterns(budget//n, left-1, n):
                    yield (n,)+tail

    all_patterns = [list(p) for p in patterns(16, 6, 1)]
    p3 = [p for p in all_patterns if prod(p) <= 8]
    require(all(sum(1-_f(r, n) for n in p) <= 3*(1-q) for p in p3), "gain bound")
    w3 = [p for p in all_patterns if p.count(1) >= 3]
    active3 = [p for p in w3 if p.count(1) == 3]
    require(all(max(p) <= 4 and sum(n > 2 for n in p) <= 1 for p in active3),
            "three-axis budget restriction")
    # One-round conflicts between degree classes with a monochromatic
    # exterior. Class 3 versus 4 needs only the two degree-four neighbors.
    class_witnesses = {}
    for v, row in enumerate(tree):
        other = {len(tree[u]) for u in row}
        if len(other) == 1:
            pair = sorted((len(row), next(iter(other))))
            class_witnesses.setdefault("%d-%d" % tuple(pair), v)
    require({"1-2", "1-3", "1-4", "2-3", "2-4"} <= set(class_witnesses), "degree conflicts")
    s11 = spine.index(11)
    require(len(tree[s11]) == 3 and sum(len(tree[u]) == 4 for u in tree[s11]) == 2,
            "degree-three witness")
    class34 = violation(s11, {u: 1 for u in [s11]+tree[s11] if len(tree[u]) >= 3})
    path = [spine.index(i) for i in range(1, 17)]
    require(all(leaves[v] for v in path if len(tree[v]) >= 3), "leaf complement premises")
    d2, d3 = [], []
    # At a degree-two spine both neighbors already have exactly three active
    # axes by leaf complementarity. A common omission is impossible even if
    # the other neighbor transmits at the largest possible four levels.
    for v in path:
        if len(tree[v]) != 2:
            continue
        require(all(len(tree[u]) >= 3 and leaves[u] for u in tree[v]), "degree-two premises")
        for u, a in permutations(tree[v]):
            d2.append([v, u, a, violation(v, {v: 1, u: 1, a: _f(r, 4)})])
    # These exclusions force all path vertices to have three active axes.
    # If either of the other neighbors uses at most two levels, reject a
    # common omission on a 3-4 edge even granting four levels to the last.
    for x, y in zip(path, path[1:]):
        require(y in tree[x], "missing spine edge")
        v, u = sorted((x, y), key=lambda i: len(tree[i]))
        if len(tree[v]) == 2:
            continue
        require((len(tree[v]), len(tree[u])) == (3, 4), "unexpected path edge")
        for a, b in permutations(i for i in tree[v] if i != u):
            require(all(i in path or len(tree[i]) == 1 for i in (a, b)), "neighbor premises")
            d3.append([v, u, a, b, violation(v, {v: 1, u: 1, a: q, b: _f(r, 4)})])
    cap = len({entry[0] for entry in d3})
    costs = _triples()
    require(costs[-1] > cap, "closed path intersection obstruction")
    return {"rho": str(rho), "sorted_allocations_b4": all_patterns,
            "w3_exactly_three_active": active3, "all_omitted_violation": omitted,
            "three_bit_slack": rigidity, "degree_pairs": class_witnesses,
            "degree_34_continuous_violation": class34,
            "path": path, "d2_exclusions": d2, "d3_exclusions": d3,
            "forced_intersection_cap": cap, "closed_path_min_by_length": costs}


def check_gcn(tree, spine, leaves, graph, owner, starts, views, side, lookup, require):
    depth = len(views)-1
    require(all(len(row) != len(tree[u]) for row in tree for u in row), "equal tree degrees")
    redblue = [int(len(tree[v]) == 3 or
                   (len(tree[v]) == 2 and all(len(tree[u]) == 4 for u in tree[v])))
               for v in range(len(spine))]
    three = [len(tree[v])-2 for v in range(len(spine))]
    for v, row in enumerate(leaves):
        redblue.extend([1-redblue[v]]*len(row))
        three.extend([(three[v]+1) % 3]*len(row))
    heads = {"constant": (0, [0]*len(tree)), "degree": (1, [len(row)-1 for row in tree]),
             "three": (2, three), "redblue": (2, redblue), "side": (depth, side)}
    profiles, records = {}, {}
    for name, (ell, roles) in heads.items():
        table = lookup(views[ell], roles)
        profiles[name], rows = _profile(graph, [roles[c] for c in owner])
        records[name] = {"round": ell, "role_by_view": table,
                         "row_profiles": profiles[name], "physical_row_ids": rows}
    cases, local = [], []
    for rho in (F(59, 4000), F(149, 10000), F(3, 200)):
        def check(name, n, width, bits):
            num = len(set(heads[name][1]))
            levels = [[1 if (6-width)*c <= j < (6-width)*(c+1) else n
                       for j in range(6)] for c in range(num)]
            cert = _positive(profiles[name], levels, rho, width, bits, require)
            cases.append({"head": name, **cert})

        check("constant", 2, 6, 6)
        check("degree", 2, 5, 5)
        check("three", 2, 4, 4)
        check("redblue", 0, 3, None)
        check("redblue", 12, 3, 11)
        check("redblue", 16, 3, 12)
        if rho == F(3, 200):
            check("redblue", 8, 3, 9)
        check("side", 2, 3, 3)
        local.append(_local(tree, spine, leaves, graph, starts, owner, rho, require))
    return {"scale": SCALE, "heads": records, "constructions": cases,
            "local_reduction_checks": local}
