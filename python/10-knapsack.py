"""MSSC 6000, Lecture 10: the knapsack problem (Python supplement).

0/1 knapsack with a full table and traceback, the one-row version (backward and
forward), the unbounded variant, and two-machine scheduling by subset sums.
Run with:  python 10-knapsack.py
"""
from itertools import product
import numpy as np


def greedy_ratio(weight, value, capacity):
    """Best value per kg first; feasible, not always optimal."""
    chosen = []
    for i in sorted(range(len(weight)), key=lambda i: -value[i] / weight[i]):
        if weight[i] <= capacity:
            chosen.append(i)
            capacity -= weight[i]
    return sorted(chosen)


def knapsack_dp(weight, value, capacity):
    """0/1 knapsack; returns (chosen item indices, value)."""
    n, V = len(weight), np.zeros((len(weight) + 1, capacity + 1))
    for i, (w, v) in enumerate(zip(weight, value), start=1):
        V[i] = V[i - 1]                                    # leave item i
        if w <= capacity:                                  # or take it
            V[i, w:] = np.maximum(V[i, w:], v + V[i - 1, :capacity + 1 - w])
    chosen, r = [], capacity
    for i in range(n, 0, -1):
        if V[i, r] > V[i - 1, r]:
            chosen, r = [i - 1] + chosen, r - weight[i - 1]
    return chosen, float(V[n, capacity])


def one_row(weight, value, capacity, backward=True):
    """Value only, O(capacity) memory. backward=False solves the unbounded problem."""
    best = [0] * (capacity + 1)
    for w, v in zip(weight, value):
        rooms = range(capacity, w - 1, -1) if backward else range(w, capacity + 1)
        for r in rooms:
            best[r] = max(best[r], v + best[r - w])
    return best[capacity]


def knapsack_brute(weight, value, capacity):
    """Optimal value by listing all subsets (small n only)."""
    return max(sum(v * z for v, z in zip(value, bag))
               for bag in product((0, 1), repeat=len(weight))
               if sum(w * z for w, z in zip(weight, bag)) <= capacity)


def unbounded_brute(weight, value, capacity):
    return max([0] + [v + unbounded_brute(weight, value, capacity - w)
                      for w, v in zip(weight, value) if w <= capacity])


def two_machines(times):
    """Earliest finish time of all programs on two identical machines."""
    reachable = {0}
    for t in times:
        reachable |= {s + t for s in reachable}
    return min(max(s, sum(times) - s) for s in reachable)


if __name__ == "__main__":
    w, v, W = [1, 3, 4, 5], [5, 14, 11, 8], 7
    g = greedy_ratio(w, v, W)
    print("greedy:", g, sum(v[i] for i in g))              # [0, 1] 19
    print("dp    :", *knapsack_dp(w, v, W))                # [1, 2] 25.0
    print("one row, backward and forward:", one_row(w, v, W), one_row(w, v, W, backward=False))

    rng = np.random.default_rng(6000)
    for _ in range(200):
        w = rng.integers(1, 11, 8).tolist()
        v = rng.integers(1, 21, 8).tolist()
        W = int(rng.integers(5, 41))
        S, best = knapsack_dp(w, v, W)
        assert best == knapsack_brute(w, v, W) == one_row(w, v, W)
        assert sum(w[i] for i in S) <= W and sum(v[i] for i in S) == best
    for _ in range(100):
        w = rng.integers(2, 8, 3).tolist()
        v = rng.integers(1, 13, 3).tolist()
        W = int(rng.integers(5, 16))
        assert one_row(w, v, W, backward=False) == unbounded_brute(w, v, W)

    assert two_machines([3, 3, 2, 2, 2]) == 6              # longest-first greedy gives 7
    print("all checks passed")
