"""MSSC 6000, Lecture 6: brute force and search spaces (Python supplement).

Generators for the four families of search spaces, the 0/1 knapsack and the
assignment problem by enumeration, and brute force as an oracle for a fast rule.
Run with:  python 06-brute-force.py
"""
from itertools import combinations, permutations, product
from math import comb, factorial
import numpy as np


def knapsack_brute(weight, value, capacity):
    """Best feasible subset by enumeration; returns (value, chosen indices)."""
    best_value, best_items = 0, []
    for z in product([0, 1], repeat=len(weight)):              # all 2^n vectors of 0 and 1
        items = [j for j, inside in enumerate(z) if inside]
        if sum(weight[j] for j in items) <= capacity:
            total = sum(value[j] for j in items)
            if total > best_value:
                best_value, best_items = total, items
    return best_value, best_items


def assignment_brute(cost):
    """Cheapest one-to-one assignment; returns (total cost, task of each worker)."""
    cost = np.asarray(cost)
    rows = np.arange(len(cost))
    return min((int(cost[rows, list(p)].sum()), p) for p in permutations(range(len(cost))))


def cheapest_free(cost):
    """Fast rule: every worker in turn takes the cheapest free task."""
    free, total = set(range(len(cost))), 0
    for row in cost:
        j = min(sorted(free), key=lambda k: row[k])
        total += int(row[j])
        free.remove(j)
    return total


def groupings(n):
    """All partitions of n things as label vectors, groups named by appearance."""
    def extend(labels):
        if len(labels) == n:
            yield tuple(labels)
            return
        for g in range(1, max(labels, default=0) + 2):         # an old group or a new one
            yield from extend(labels + [g])
    yield from extend([])


def bell_numbers(m):
    """B_0, ..., B_m from B_{n+1} = sum_k C(n, k) B_k."""
    bell = [1]
    for n in range(m):
        bell.append(sum(comb(n, k) * bell[k] for k in range(n + 1)))
    return bell


if __name__ == "__main__":
    print(knapsack_brute([2, 7, 8, 6], [6, 13, 15, 14], 13))       # (27, [1, 3])

    hours = [[5, 3, 8, 9], [4, 6, 2, 7], [6, 7, 1, 5], [3, 8, 6, 4]]
    print(assignment_brute(hours))                                 # (12, (1, 0, 2, 3))

    # count the spaces: subsets, orders, labels, groupings
    assert len(list(product([0, 1], repeat=5))) == 2**5
    assert len(list(permutations(range(5)))) == factorial(5)
    assert len(list(combinations(range(6), 2))) == comb(6, 2)
    bell = bell_numbers(8)
    assert all(len(set(groupings(n))) == bell[n] for n in range(1, 8))
    print("Bell numbers:", bell)

    # groupings that are not cuts of 1, 2, 3 into consecutive blocks
    print([g for g in groupings(3) if list(g) != sorted(g)])       # [(1, 2, 1)]

    # the oracle measures how often the fast rule is optimal
    rng = np.random.default_rng(6006)
    for n in (2, 4, 6):
        wins = 0
        for _ in range(200):
            cost = rng.integers(1, 31, size=(n, n))
            best = assignment_brute(cost)[0]
            assert cheapest_free(cost) >= best
            wins += cheapest_free(cost) == best
        print(f"n = {n}: rule optimal in {wins / 200:.0%} of the instances")
