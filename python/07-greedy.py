"""MSSC 6000, Lecture 7: greedy algorithms (Python supplement).

Interval scheduling with three greedy rules, a brute-force oracle, and greedy
graph coloring. Run with:  python 07-greedy.py
"""
from itertools import combinations
import numpy as np


def interval_schedule(start, finish):
    """Earliest-finish greedy schedule; returns the accepted job indices."""
    order = sorted(range(len(start)), key=lambda j: finish[j])
    chosen, free_from = [], float("-inf")
    for j in order:
        if start[j] >= free_from:
            chosen.append(j)
            free_from = finish[j]
    return sorted(chosen)


def schedule_by_rule(start, finish, key):
    """Accept jobs in the order given by `key` whenever they fit."""
    chosen = []
    for j in sorted(range(len(start)), key=key):
        if all(finish[j] <= start[i] or finish[i] <= start[j] for i in chosen):
            chosen.append(j)
    return sorted(chosen)


def schedule_brute(start, finish):
    """Largest compatible subset by enumeration (small n only)."""
    n = len(start)
    for size in range(n, 0, -1):
        for subset in combinations(sorted(range(n), key=lambda j: start[j]), size):
            if all(finish[a] <= start[b] for a, b in zip(subset, subset[1:])):
                return sorted(subset)
    return []


def greedy_color(adj):
    """Greedy coloring, most connected vertex first. Colors start at 1."""
    n = len(adj)
    color = np.zeros(n, dtype=int)
    for v in np.argsort(-adj.sum(axis=1), kind="stable"):
        taken = set(color[adj[v] == 1])
        color[v] = next(c for c in range(1, n + 1) if c not in taken)
    return color


if __name__ == "__main__":
    start, finish = [1, 3, 0, 5, 3, 5, 6, 8], [4, 5, 6, 7, 9, 9, 10, 11]
    print("earliest finish:", interval_schedule(start, finish))   # [0, 3, 7]
    print("earliest start :", schedule_by_rule(start, finish, key=lambda j: start[j]))

    rng = np.random.default_rng(6000)
    for _ in range(200):                                          # check against the oracle
        s = rng.integers(0, 21, size=9)
        f = s + rng.integers(1, 8, size=9)
        assert len(interval_schedule(s, f)) == len(schedule_brute(s, f))
    print("earliest finish matched brute force on 200 random instances")

    A = np.zeros((7, 7), dtype=int)
    for i, j in [(1, 2), (1, 3), (2, 3), (3, 4), (4, 5), (4, 6), (5, 6), (2, 7), (6, 7)]:
        A[i - 1, j - 1] = A[j - 1, i - 1] = 1
    col = greedy_color(A)
    assert all(col[i] != col[j] for i, j in zip(*np.nonzero(A)))
    print("greedy coloring:", col)
