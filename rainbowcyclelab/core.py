"""Rainbow independent sets on cycles and max-degree-two graphs.

Lab model (defined here, inspired by the abstract of arXiv:2612.38967;
the authors' proofs are not reproduced):

* A graph is a vertex count plus an adjacency bitmask per vertex.
* A family is an ordered tuple of independent sets (bitmasks), repetitions
  allowed, each of a fixed size n.
* A rainbow independent set of size m picks m distinct, pairwise
  nonadjacent vertices, each from a different index of the family.

Everything is exact integer / Fraction arithmetic, standard library only.
"""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement


# ---------------------------------------------------------------- graphs

def cycle(t):
    """Adjacency masks of the cycle C_t (vertices 0..t-1)."""
    if t < 3:
        raise ValueError("cycle needs t >= 3")
    adj = []
    for v in range(t):
        adj.append((1 << ((v - 1) % t)) | (1 << ((v + 1) % t)))
    return tuple(adj)


def path(t):
    adj = [0] * t
    for v in range(t - 1):
        adj[v] |= 1 << (v + 1)
        adj[v + 1] |= 1 << v
    return tuple(adj)


def disjoint_union(*graphs):
    """Adjacency masks of the disjoint union, vertices relabelled in order."""
    adj = []
    offset = 0
    for g in graphs:
        for mask in g:
            adj.append(mask << offset)
        offset += len(g)
    return tuple(adj)


def complete_bipartite(a, b):
    adj = []
    for v in range(a):
        adj.append(((1 << b) - 1) << a)
    for v in range(b):
        adj.append((1 << a) - 1)
    return tuple(adj)


def max_degree(adj):
    return max(bin(m).count("1") for m in adj)


def is_independent(adj, mask):
    m = mask
    while m:
        low = m & -m
        v = low.bit_length() - 1
        if adj[v] & mask:
            return False
        m ^= low
    return True


def independent_sets(adj, size):
    """All independent sets of the given size, as bitmasks, sorted."""
    out = []
    for verts in combinations(range(len(adj)), size):
        mask = 0
        for v in verts:
            mask |= 1 << v
        if is_independent(adj, mask):
            out.append(mask)
    return out


def gap_type(t, mask):
    """Sorted tuple of gaps (non-chosen vertices) between consecutive
    chosen vertices on C_t.  Sums to t - |mask|."""
    verts = [v for v in range(t) if mask >> v & 1]
    gaps = []
    for i, v in enumerate(verts):
        w = verts[(i + 1) % len(verts)]
        gaps.append((w - v - 1) % t)
    return tuple(sorted(gaps))


# ------------------------------------------------------------- rainbow oracle

def rainbow_assignments(adj, family, m):
    """All rainbow independent sets of size m as (index_tuple, vertex_tuple)
    with indices increasing.  Backtracking oracle."""
    k = len(family)
    out = []

    def rec(start, chosen_idx, chosen_mask, blocked):
        if len(chosen_idx) == m:
            verts = tuple(v for v in range(len(adj)) if chosen_mask >> v & 1)
            out.append((tuple(chosen_idx), verts))
            return
        # prune: not enough indices left
        for i in range(start, k - (m - len(chosen_idx)) + 1):
            avail = family[i] & ~blocked
            while avail:
                low = avail & -avail
                v = low.bit_length() - 1
                rec(i + 1, chosen_idx + [i],
                    chosen_mask | low, blocked | low | adj[v])
                avail ^= low

    if m == 0:
        return [((), ())]
    rec(0, [], 0, 0)
    return out


def has_rainbow(adj, family, m):
    """Backtracking existence check with early exit."""
    k = len(family)
    if m == 0:
        return True
    if k < m:
        return False

    def rec(start, need, blocked):
        if need == 0:
            return True
        for i in range(start, k - need + 1):
            avail = family[i] & ~blocked
            while avail:
                low = avail & -avail
                v = low.bit_length() - 1
                if rec(i + 1, need - 1, blocked | low | adj[v]):
                    return True
                avail ^= low
        return False

    return rec(0, m, 0)


def max_rainbow_size(adj, family):
    for m in range(min(len(family), len(adj)), -1, -1):
        if has_rainbow(adj, family, m):
            return m
    return 0


def transversal_max(adj, family):
    """Largest system of distinct representatives ignoring adjacency
    (bipartite matching, Kuhn's algorithm).  Contrast with rainbow."""
    match_of_vertex = {}

    def try_assign(i, seen):
        avail = family[i]
        while avail:
            low = avail & -avail
            v = low.bit_length() - 1
            avail ^= low
            if v in seen:
                continue
            seen.add(v)
            if v not in match_of_vertex or try_assign(match_of_vertex[v], seen):
                match_of_vertex[v] = i
                return True
        return False

    total = 0
    for i in range(len(family)):
        if try_assign(i, set()):
            total += 1
    return total


# ------------------------------------------------------------------ census

def census(adj, n, k, m, with_dist=True):
    """Exact census over all ordered families of k independent n-sets.

    Returns dict with family count, how many have a rainbow m-set, the
    distribution of max rainbow size, and failure examples (first few).
    Families are enumerated up to permutation (multisets) and weighted by
    their multinomial multiplicity, which is exact because the rainbow
    property is permutation-invariant.
    """
    sets = independent_sets(adj, n)
    total = 0
    good = 0
    dist = {}
    failures = []
    from math import factorial
    for combo in combinations_with_replacement(range(len(sets)), k):
        # multinomial weight
        weight = factorial(k)
        run = 1
        for a, b in zip(combo, combo[1:] + (None,)):
            if a == b:
                run += 1
            else:
                weight //= factorial(run)
                run = 1
        family = tuple(sets[i] for i in combo)
        total += weight
        if has_rainbow(adj, family, m):
            good += weight
        else:
            if len(failures) < 5:
                failures.append(family)
        if with_dist:
            r = max_rainbow_size(adj, family)
            dist[r] = dist.get(r, 0) + weight
    return {
        "sets": len(sets),
        "families": total,
        "good": good,
        "fraction": Fraction(good, total) if total else None,
        "max_rainbow_dist": dict(sorted(dist.items())),
        "failures": failures,
    }


def rainbow_count_stats(adj, n, k, m):
    """Distribution (over ordered families) of the number of rainbow
    assignments and of distinct rainbow vertex sets."""
    sets = independent_sets(adj, n)
    from math import factorial
    assign_dist = {}
    vertex_dist = {}
    total = 0
    min_assign = None
    min_families = []
    for combo in combinations_with_replacement(range(len(sets)), k):
        weight = factorial(k)
        run = 1
        for a, b in zip(combo, combo[1:] + (None,)):
            if a == b:
                run += 1
            else:
                weight //= factorial(run)
                run = 1
        family = tuple(sets[i] for i in combo)
        total += weight
        ras = rainbow_assignments(adj, family, m)
        a = len(ras)
        v = len({verts for _, verts in ras})
        assign_dist[a] = assign_dist.get(a, 0) + weight
        vertex_dist[v] = vertex_dist.get(v, 0) + weight
        if min_assign is None or a < min_assign:
            min_assign = a
            min_families = [family]
        elif a == min_assign and len(min_families) < 5:
            min_families.append(family)
    mean_assign = Fraction(
        sum(a * c for a, c in assign_dist.items()), total)
    mean_vertex = Fraction(
        sum(v * c for v, c in vertex_dist.items()), total)
    return {
        "families": total,
        "assign_dist": dict(sorted(assign_dist.items())),
        "vertex_dist": dict(sorted(vertex_dist.items())),
        "mean_assign": mean_assign,
        "mean_vertex": mean_vertex,
        "min_assign": min_assign,
        "min_families": min_families,
    }


def diversity_stats(adj, n, k, m):
    """Mean rainbow-assignment count grouped by number of distinct sets
    in the family (ordered families, exact Fractions)."""
    sets = independent_sets(adj, n)
    from math import factorial
    agg = {}
    for combo in combinations_with_replacement(range(len(sets)), k):
        weight = factorial(k)
        run = 1
        for a, b in zip(combo, combo[1:] + (None,)):
            if a == b:
                run += 1
            else:
                weight //= factorial(run)
                run = 1
        family = tuple(sets[i] for i in combo)
        d = len(set(combo))
        a = len(rainbow_assignments(adj, family, m))
        cnt, tot = agg.get(d, (0, 0))
        agg[d] = (cnt + weight, tot + weight * a)
    return {d: (cnt, Fraction(tot, cnt)) for d, (cnt, tot) in sorted(agg.items())}


# ------------------------------------------------------------------ greedy

def greedy(adj, family, order, vertex_key=None):
    """Greedy rainbow construction: visit indices in `order`, take the
    available vertex minimising vertex_key(v, blocked, family) (default:
    smallest label).  Returns number of vertices taken."""
    blocked = 0
    taken = 0
    for i in order:
        avail = [v for v in range(len(adj))
                 if family[i] >> v & 1 and not (blocked >> v & 1)]
        if not avail:
            continue
        if vertex_key is None:
            v = avail[0]
        else:
            v = min(avail, key=lambda x: vertex_key(x, blocked, family))
        blocked |= (1 << v) | adj[v]
        taken += 1
    return taken


def greedy_census(adj, n, k, m, strategy):
    """Fraction of ordered families where a greedy strategy reaches m,
    although the oracle guarantees it (when it does).  Strategies:
    'label' (index order, smallest vertex), 'reverse', 'most_constrained'
    (fewest available vertices first, recomputed), 'least_blocking'
    (vertex blocking fewest family vertices)."""
    sets = independent_sets(adj, n)
    from math import factorial
    total = 0
    ok = 0
    worst = None
    for combo in combinations_with_replacement(range(len(sets)), k):
        weight = factorial(k)
        run = 1
        for a, b in zip(combo, combo[1:] + (None,)):
            if a == b:
                run += 1
            else:
                weight //= factorial(run)
                run = 1
        family = tuple(sets[i] for i in combo)
        total += weight
        if strategy == "label":
            got = greedy(adj, family, range(k))
        elif strategy == "reverse":
            got = greedy(adj, family, reversed(range(k)))
        elif strategy == "least_blocking":
            def key(v, blocked, fam):
                block = (1 << v) | adj[v]
                return sum(bin(s & block & ~blocked).count("1") for s in fam)
            got = greedy(adj, family, range(k), vertex_key=key)
        elif strategy == "most_constrained":
            got = _greedy_most_constrained(adj, family)
        else:
            raise ValueError(strategy)
        if got >= m:
            ok += weight
        if worst is None or got < worst:
            worst = got
    return {"families": total, "ok": ok,
            "fraction": Fraction(ok, total), "worst": worst}


def _greedy_most_constrained(adj, family):
    blocked = 0
    remaining = set(range(len(family)))
    taken = 0
    while remaining:
        def avail_count(i):
            return bin(family[i] & ~blocked).count("1")
        i = min(remaining, key=lambda j: (avail_count(j), j))
        remaining.discard(i)
        avail = family[i] & ~blocked
        if not avail:
            continue
        v = (avail & -avail).bit_length() - 1
        blocked |= (1 << v) | adj[v]
        taken += 1
    return taken


# ------------------------------------------------------- degree-two census

def degree_two_graphs(max_vertices):
    """One representative of each isomorphism type of graph with maximum
    degree <= 2 and at most max_vertices vertices, built as a disjoint
    union of paths P_a (a>=1) and cycles C_a (a>=3), components sorted.
    Returns list of (component_spec, adjacency)."""
    components = [("P", a) for a in range(1, max_vertices + 1)]
    components += [("C", a) for a in range(3, max_vertices + 1)]
    out = []

    def rec(start, budget, chosen):
        if chosen:
            graphs = []
            for kind, a in chosen:
                graphs.append(path(a) if kind == "P" else cycle(a))
            out.append((tuple(chosen), disjoint_union(*graphs)))
        for idx in range(start, len(components)):
            kind, a = components[idx]
            if a > budget:
                continue
            # canonical: component sizes nondecreasing, P before C at tie
            if chosen and (a, kind) < (chosen[-1][1], chosen[-1][0]):
                continue
            rec(idx, budget - a, chosen + [(kind, a)])

    rec(0, max_vertices, [])
    return out
