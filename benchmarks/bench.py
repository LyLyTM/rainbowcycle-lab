"""Exact census tables for rainbowcycle-lab.  Run: python3 -m benchmarks.bench"""
import time
from collections import Counter

from rainbowcyclelab.core import (
    census, complete_bipartite, cycle, degree_two_graphs, diversity_stats,
    gap_type, greedy_census, independent_sets, rainbow_assignments,
    rainbow_count_stats,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    start = time.time()

    table("1. Threshold: families of n independent n-sets on C_t, rainbow n")
    for n, t in [(2, 4), (2, 5), (3, 6), (3, 7), (3, 9), (4, 8), (4, 9),
                 (4, 10), (4, 11), (5, 10), (5, 11), (5, 12), (6, 12),
                 (6, 13), (7, 15)]:
        c = census(cycle(t), n, n, n, with_dist=False)
        print(f"n={n} t={t:2d} sets={c['sets']:3d} families={c['families']:>10d} "
              f"rainbow fraction={c['fraction']}")

    table("2. k sweep on C_{2n+1}: k sets of size n, rainbow m")
    for n in range(2, 6):
        adj = cycle(2 * n + 1)
        for k in range(n - 1, n + 2):
            for m in (n - 1, n):
                if m > k:
                    continue
                c = census(adj, n, k, m, with_dist=False)
                print(f"n={n} k={k} m={m} fraction={c['fraction']}")

    table("3. Max degree <= 2 census: k=n-1 sets of size n, rainbow n-1")
    for maxv, n in [(8, 2), (8, 3), (7, 4)]:
        total = good = types = 0
        for _spec, adj in degree_two_graphs(maxv):
            if not independent_sets(adj, n):
                continue
            types += 1
            c = census(adj, n, n - 1, n - 1, with_dist=False)
            total += c["families"]
            good += c["good"]
        print(f"vertices<={maxv} n={n} graph types with sets={types} "
              f"families={total} good={good}")

    table("4. Rainbow assignment counts on C_{2n+1}, k=m=n")
    for n in range(3, 6):
        r = rainbow_count_stats(cycle(2 * n + 1), n, n, n)
        print(f"n={n} mean_assign={r['mean_assign']} "
              f"(~{float(r['mean_assign']):.3f}) "
              f"mean_vertex_sets={r['mean_vertex']} min_assign={r['min_assign']} "
              f"vertex_dist={r['vertex_dist']}")

    table("5. Diversity: mean assignments by #distinct sets (C9, n=4 / C11, n=5)")
    for n, t in [(4, 9), (5, 11)]:
        d = diversity_stats(cycle(t), n, n, n)
        print(f"n={n} t={t}: " + ", ".join(
            f"distinct={k}: families={v[0]} mean={v[1]}"
            for k, v in d.items()))

    table("6. Greedy strategies vs oracle guarantee (k=m=n)")
    for n, t in [(3, 7), (4, 9), (4, 10), (5, 11)]:
        for strat in ("label", "reverse", "least_blocking",
                      "most_constrained"):
            g = greedy_census(cycle(t), n, n, n, strat)
            print(f"n={n} t={t} {strat:17s} success={g['fraction']} "
                  f"(~{float(g['fraction']):.4f}) worst={g['worst']}")

    table("7. Gap types of independent n-sets on C_t")
    for n, t in [(4, 9), (4, 10), (4, 11), (5, 12)]:
        print(f"n={n} t={t}: "
              f"{dict(Counter(gap_type(t, s) for s in independent_sets(cycle(t), n)))}")

    table("8. Degree contrast K_{n,n}: k=n-1 sets of size n, rainbow n-1")
    for n in range(2, 6):
        c = census(complete_bipartite(n, n), n, n - 1, n - 1,
                   with_dist=False)
        print(f"K_{{{n},{n}}} sets={c['sets']} families={c['families']} "
              f"fraction={c['fraction']}")

    table("9. Two rotations on C_{2n+1}: a copies of A, n-a of rot(A,d)")
    for n in (4, 5):
        t = 2 * n + 1
        adj = cycle(t)
        base = independent_sets(adj, n)[0]
        for d in range(t):
            rot = sum(1 << ((v + d) % t) for v in range(t) if base >> v & 1)
            row = [len(rainbow_assignments(
                adj, tuple([base] * a + [rot] * (n - a)), n))
                for a in range(n + 1)]
            inter = bin(base & rot).count("1")
            print(f"n={n} d={d:2d} |A cap rot|={inter} counts_by_a={row}")

    print(f"\ntotal {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
