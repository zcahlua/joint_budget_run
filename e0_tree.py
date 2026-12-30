"""Physical three-step walk, C/C+ constructions and four-round marked views."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod

SCALE = 10**24


def _walk3(adj):
    out = []
    for v in range(len(adj)):
        row = {v: F(1)}
        for _ in range(3):
            after = Counter()
            for u, weight in row.items():
                part = weight / len(adj[u])
                for w in adj[u]:
                    after[w] += part
            row = after
        out.append(dict(sorted(row.items())))
    return out


def _ball(adj, v, radius):
    seen = {v}
    for _ in range(radius):
        seen.update({u for w in seen for u in adj[w]})
    return seen


def _marking(h, tree, leaves, c4, side, wl, lookup, require):
    marks = [30*j+t for j in range(h) for t in (19, 27)]
    colors = wl(tree, 4, [int(v in marks) for v in range(len(tree))])
    label = lookup(colors[4], side)
    balls = [_ball(tree, v, 4) for v in range(len(tree))]
    atoms, used = [], set()
    lower = 0
    for offset in (3, 10):
        witnesses = [leaves[15*k+offset][0] for k in range(2*h+1)]
        require(len({c4[v] for v in witnesses}) == 1, "packing WL mismatch")
        sides = Counter(side[v] for v in witnesses)
        require(len(sides) == 2, "packing missing one side")
        lower += min(sides.values())
        for v in witnesses:
            require(used.isdisjoint(balls[v]), "packing overlaps")
            used.update(balls[v])
        atoms.append({"leaves": witnesses, "sizes_by_side": [sides[0], sides[1]]})
    conflicts = []
    for u, v in combinations(range(len(tree)), 2):
        if c4[u] == c4[v] and side[u] != side[v]:
            hits = sorted(set(marks) & (balls[u] | balls[v]))
            require(hits, "uncovered unmarked conflict")
            conflicts.append([u, v, hits])
    require(lower == len(marks) == 2*h and bool(conflicts), "inexact marking threshold")
    return {"marked": marks, "marked_WL": colors, "side_by_marked_view": label,
            "closed_balls": [sorted(row) for row in balls],
            "conflicts_and_hits": conflicts, "packing": atoms, "packing_lower": lower,
            "excluded_support_sizes": [0, 2*h-1]}


def _heads(spine, leaves):
    def base(i):
        return (i//3 + int(i % 3 == 1)) % 5

    def penultimate(i):
        anchors = [(1, 1), (4, 2), (7, 3), (14, 4), (17, 0)]
        if i <= 1:
            return i % 2
        if i >= 17:
            return (i-17) % 2
        for (a, x), (b, y) in zip(anchors, anchors[1:]):
            if a <= i <= b:
                return x if (i-a) % 2 == 0 else y
        raise ValueError("invalid penultimate spine position")

    first, last = spine[0], spine[-1]
    four = [base(i) for i in spine]
    five = list(four)
    five[:3], five[-4:] = [2, 1, 2], [3, 4, 3, 4]
    near = [penultimate(i) for i in spine]
    for v, i in enumerate(spine):
        if not leaves[v]:
            continue
        f4 = base(i+1)
        if i <= first+2:
            f5 = 3-five[v]
        elif i >= last-3:
            f5 = 7-five[v]
        else:
            f5 = 3 if i % 15 == 12 else f4
        if i in (1, 7, 14):
            fn = {1: 0, 7: 4, 14: 3}[i]
        else:
            adjacent = {penultimate(j) for j in (i-1, i+1) if first <= j <= last}
            if len(adjacent) != 1:
                raise ValueError("ambiguous leaf color")
            fn = adjacent.pop()
        four.extend([f4]*len(leaves[v]))
        five.extend([f5]*len(leaves[v]))
        near.extend([fn]*len(leaves[v]))
    return four, five, near


def _levels(k, t=None, center=None):
    table = [[1]*5 for _ in range(5)]
    for i, row in enumerate(table):
        row[i] = k if t is None else t
        for direction in (1, -1):
            # In cyclic order from center the special edges are (4,0),
            # (0,1), (2,3). The directed axis is j_(i +/- 2).
            left = i if direction == 1 else i-1
            special = center is None or (left-center) % 5 in (0, 2, 4)
            row[(i+2*direction) % 5] = k if special else k+1
    return table


def _sides(n):
    return [[1, 1, n, n, 2], [n, n, 1, 1, 2]]


@lru_cache(maxsize=512)
def _f(r, n):
    if r == 1:
        return F(1, n)
    return (r-1)/(r**n-1)


def _minimum_n(r, t):
    hi = 1
    while _f(r, hi) > t:
        hi *= 2
    lo = 0
    while hi-lo > 1:
        mid = (hi+lo)//2
        if _f(r, mid) <= t:
            hi = mid
        else:
            lo = mid
    return hi


def _threshold(g, s):
    r = 1+(1+s)/50
    return sum(w*_f(r, n) for n, w in g.items())


def _isolate(g):
    # g is positive and nonincreasing in s. The zero of s-g(s) is unique.
    lo, hi = F(0), F(1, 48)
    if not (all(w > 0 and n > 1 for n, w in g.items()) and
            lo < _threshold(g, lo) and hi > _threshold(g, hi)):
        raise ValueError("unbracketed endpoint")
    for _ in range(40):
        s = (lo+hi)/2
        t = _threshold(g, s)
        if s < t:
            lo = s
        elif s > t:
            hi = s
        else:
            lo, hi = (lo+s)/2, (s+hi)/2
    return lo, hi


def _render(terms):
    return [[n, str(w)] for n, w in sorted(terms.items()) if w]


class _Point:
    """Evaluate 1+s - sum_j w_j F_j at a rational sample or an isolated root."""
    def __init__(self, lo, hi, ratio=F(1, 25), root=None):
        self.lo = lo
        self.hi = hi
        self.root = root
        self.rlo = 1+ratio*(1+lo)/2
        self.rhi = 1+ratio*(1+hi)/2
        self.answers = {}

    def check(self, weights):
        key = tuple(sorted(weights.items()))
        if key in self.answers:
            return self.answers[key]
        if self.root is None:
            exact = 1+self.lo-sum(w*_f(self.rlo, n) for n, w in weights.items())
            lower = upper = exact
        else:
            # At equality substitute the defining relation for s. Collect
            # constants into F_1 and cancel all coefficients before bounding.
            coeff = Counter({1: F(1)})
            coeff.update(self.root)
            coeff.subtract(weights)
            lower = upper = F(0)
            for n, w in coeff.items():
                if w:
                    a, b = w*_f(self.rhi, n), w*_f(self.rlo, n)
                    lower += min(a, b)
                    upper += max(a, b)
        if lower == upper == 0:
            sign = 0
        elif lower > 0:
            sign = 1
        elif upper < 0:
            sign = -1
        else:
            raise ArithmeticError("unresolved sign at an implicit root")
        result = [sign, lower*SCALE//1, -((-upper*SCALE)//1)]
        self.answers[key] = result
        return result


class _Tables:
    def __init__(self, heads, q, require):
        self.heads = heads
        self.q = q
        self.require = require
        self.records = []
        self.ids = {}
        self.signatures = []

    def add(self, head, levels):
        key = head, tuple(map(tuple, levels))
        if key in self.ids:
            return self.ids[key]
        roles = self.heads[head]
        self.require(set(roles) == set(range(len(levels))), "missing T role")
        self.require(all(len(row) == 5 and min(row) >= 1 and
                         sum(n > 1 for n in row) <= 3 for row in levels), "T width")
        signatures, rows = {}, []
        for v, probs in enumerate(self.q):
            axes = []
            for j in range(5):
                coeff = Counter({levels[roles[v]][j]: F(1)})
                for u, p in probs.items():
                    coeff[levels[roles[u]][j]] += p
                sig = tuple(sorted(coeff.items()))
                axes.append(signatures.setdefault(sig, len(signatures)))
            rows.append(axes)
        idx = len(self.records)
        self.ids[key] = idx
        self.signatures.append([dict(sig) for sig in signatures])
        words = max(map(prod, levels))
        self.records.append({"head": head, "levels": levels, "max_words": words,
                             "bits": (words-1).bit_length(), "row_axis_ids": rows,
                             "uncertainty_coefficients": [_render(w) for w in self.signatures[idx]]})
        return idx

    def evaluate(self, idx, point, expect=None):
        margins = [point.check(w) for w in self.signatures[idx]]
        passes = min(b[0] for b in margins) >= 0
        self.require(expect is None or passes == expect, "table/threshold mismatch at " + str(idx))
        return {"table": idx, "feasible": passes, "margins": margins}


def _roots(tables, depth, require):
    # Explicit heads attaining the C+ threshold on each interval. A failed
    # table is only an exclusion of that table, not of all possible codes.
    designs = [
        ("F362", "D", 18, _sides(362), {362: F(1)}),
        ("F256", "D", 17, _sides(256), {256: F(1)}),
        ("F64", "4", 18, _levels(64), {64: F(1)}),
        ("T12", "D-1", 17, _levels(50, 51, 2), {50: F(11, 12), 51: F(1, 12)}),
        ("T16", "5", 17, _levels(50, 51, 0), {50: F(15, 16), 51: F(1, 16)}),
        ("F50", "4", 17, _levels(50), {50: F(1)}),
    ]
    ids, brackets = [], []
    for name, head, bits, levels, g in designs:
        idx = tables.add(head, levels)
        require(tables.records[idx]["bits"] == bits, "boundary budget")
        ids.append(idx)
        lo, hi = _isolate(g)
        require(lo < _threshold(g, lo) and hi > _threshold(g, hi), "root bracket")
        require(not brackets or brackets[-1][1] < lo, "root order")
        brackets.append((lo, hi))
    roots = []
    for pos, (name, head, bits, _, g) in enumerate(designs):
        lo, hi = brackets[pos]
        cases = {}
        for side, point in [("left", _Point(lo, lo)), ("root", _Point(lo, hi, root=g)),
                            ("right", _Point(hi, hi))]:
            tests = [tables.evaluate(idx, point, j < pos or (j == pos and side != "left"))
                     for j, idx in enumerate(ids)]
            if side == "root":
                require(min(m[0] for m in tests[pos]["margins"]) == 0, "root lacks tight row")
            hits = {}
            for budget in (17, 18):
                support = [{"4": 4, "5": 5, "D-1": depth-1, "D": depth}[d[1]]
                           for d, t in zip(designs, tests) if d[2] <= budget and t["feasible"]]
                hits[str(budget)] = min(support, default=None)
            cases[side] = {"tests": tests, "earliest_tested_witness": hits}
        roots.append({"name": name, "defining_F_coefficients": _render(g),
                      "s_bracket": [str(lo), str(hi)], "rho_bracket": [
                          str((1+s)/(101+s)) for s in (lo, hi)], "cases": cases})
    return roots


def _examples(tables, depth, require):
    inputs = []
    for rho in (F(1, 100), F(201, 20000), F(101, 10000)):
        inputs.append((F(1, 25), 100*rho/(1-rho)-1))
    inputs.extend((ratio, F(1, 99)) for ratio in (F(1, 2), F(1)))
    inputs.extend((F(0), F(1, n)) for n in (49, 51, 100))
    samples = []
    for ratio, s in inputs:
        require(0 < s < F(1, 48), "outside C window")
        p = _Point(s, s, ratio)
        r = p.rlo
        n, m = (_minimum_n(r, t) for t in (s, 8*s/7))
        b = (n**3-1).bit_length()
        require(2*m**3 > n**3 and 2*n*n <= 2**(b-2), "C integer bounds")
        mid = tables.evaluate(tables.add("4", _levels(n)), p, True)
        late = tables.evaluate(tables.add("D", _sides(n)), p, True)
        # Compare the candidate B-1 against the explicit C+ expressions.
        # Outside the original ratio this reports checks of the given heads.
        w = 2**(b-1)
        k = 1
        while (k+1)**3 <= w:
            k += 1
        t = w//(k*(k+1))
        require(k < n and _f(r, k) > s, "cube or rounding")
        extra = []
        if t >= k+1:
            for head, center, divisor in [("5", 0, 16), ("D-1", 2, 12)]:
                idx = tables.add(head, _levels(k, t, center))
                require(tables.records[idx]["max_words"] <= w, "mixed word cap")
                eligible = divisor*s >= (divisor-1)*_f(r, k)+_f(r, t)
                extra.append(tables.evaluate(idx, p, eligible))
        sample = {"s": str(s), "r": str(r), "n": n, "n_8s_over_7": m, "B": b,
                  "theta": str((1+s)/2), "early": mid, "late": late,
                  "B_minus_1": {"W": w, "K": k, "t_star": t, "mixed": extra},
                  "mixed_point_lower_words": m**3}
        if ratio:
            sample.update({"delta_over_a": str(ratio), "rho": str((r-1)/(r+1))})
        else:
            sample["epsilon_over_R"] = str((1+s)/2)
        if ratio == F(1, 25):
            # The original C+ reduction gives the intervening B-1 hit.
            rounds = [5, depth-1]
            h1 = next((rounds[i] for i, tcase in enumerate(extra) if tcase["feasible"]), depth)
            sample["Cplus_reduced_hits"] = {"B": 4, "B_minus_1": h1, "B_minus_2": depth}
        samples.append(sample)
    require([ex["B"] for ex in samples[:3]] == [18, 17, 16], "relative sample budgets")
    require(samples[0]["mixed_point_lower_words"] > 2**17, "one-percent mixed lower bound")
    return samples


def _closed_walks(views, spine, q, require):
    # Verify the third-round C5 obstruction without using the four-round head.
    a, b = [[spine.index(i) for i in seq] for seq in
            ((2, 5, 8, 11, 14, 17), (3, 6, 9, 12, 15, 18))]
    c = views[3]
    for path in (a, b):
        require(all(y in q[x] for x, y in zip(path, path[1:])) and c[path[0]] == c[path[-1]],
                "third-round closed support walk")
    require(c[a[0]] == c[b[1]] and c[a[1]] == c[b[0]] and b[3] in q[a[3]],
            "third-round reversed edge or chord")

    def cycles(path):
        mappings = [{c[path[0]]: 0}]
        for x, y in zip(path, path[1:]):
            mappings = [{**t, c[y]: z} for t in mappings for z in ((t[c[x]]-1) % 5,
                                                                   (t[c[x]]+1) % 5)
                        if t.get(c[y], z) == z]
        return mappings

    left, right = cycles(a), cycles(b)
    # Rotating colors fixes a[0] to 0. Test all rotations of the second walk.
    compatible = 0
    for x in left:
        for y in right:
            for shift in range(5):
                if all(x[k] == (y[k]+shift) % 5 for k in x.keys() & y.keys()):
                    compatible += 1
                    require((x[c[a[3]]]-y[c[b[3]]]-shift) % 5 not in (1, 4),
                            "third-round C5 obstruction failed")
    return {"walks": [a, b], "compatible_before_chord": compatible,
            "closing_edge": [a[3], b[3]]}


def check_tree(h, tree, spine, leaves, views, side, wl, lookup, require):
    depth = len(views)-1
    q = _walk3(tree)
    for v, row in enumerate(q):
        require(sum(row.values()) == 1 and min(row.values()) >= F(1, 48), "walk weight")
        require(set(row) == {u for u in _ball(tree, v, 3) if side[u] != side[v]},
                "three-step support")
    four, five, near = _heads(spine, leaves)
    headers = {"4": four, "5": five, "D-1": near, "D": side}
    heads = {}
    for name, ell in (("4", 4), ("5", 5), ("D-1", depth-1), ("D", depth)):
        roles = headers[name]
        table = lookup(views[ell], roles)
        if name != "D":
            require(all((roles[u]-roles[v]) % 5 in (1, 4)
                        for v, row in enumerate(q) for u in row), "C5 support map")
        heads[name] = {"round": ell, "roles": roles, "role_by_view": table}
    heads["5"]["role_by_view_at_D_minus_2"] = lookup(views[depth-2], five)
    marking = _marking(h, tree, leaves, views[4], side, wl, lookup, require)
    tables = _Tables(headers, q, require)
    samples = _examples(tables, depth, require)
    roots = _roots(tables, depth, require)
    # Marked c4 uses the same bipartition and rows as the late unmarked table.
    marking["one_percent_table"] = samples[0]["late"]["table"]
    marking["unmarked_four_round_table"] = samples[0]["early"]["table"]
    return {"Q": [[[u, str(p)] for u, p in row.items()] for row in q],
            "scale": SCALE, "heads": heads, "closed_walks": _closed_walks(views, spine, q, require),
            "tables": tables.records, "examples": samples, "roots": roots, "marking": marking}
