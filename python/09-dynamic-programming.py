"""MSSC 6000, Lecture 9: dynamic programming I (Python supplement).

Fibonacci with and without memoization, minimum coins (memoized and bottom-up),
weighted interval scheduling, optimal cuts of a time series, and edit distance.
Run with:  python 09-dynamic-programming.py
"""
from bisect import bisect_right
from functools import lru_cache
from itertools import combinations
import numpy as np


def fib_naive(n, counter):
    counter[0] += 1
    return n if n <= 1 else fib_naive(n - 1, counter) + fib_naive(n - 2, counter)


@lru_cache(maxsize=None)
def fib_memo(n):
    return n if n <= 1 else fib_memo(n - 1) + fib_memo(n - 2)


def min_coins_brute(amount, coins):
    """Try every first coin (exponential time)."""
    if amount == 0:
        return 0
    return 1 + min((min_coins_brute(amount - c, coins) for c in coins if c <= amount),
                   default=float("inf"))


def min_coins_memo(amount, coins):
    """Fewest coins for `amount`: the brute-force recursion plus one decorator."""
    @lru_cache(maxsize=None)
    def best(a):
        if a == 0:
            return 0
        return 1 + min((best(a - c) for c in coins if c <= a), default=float("inf"))
    return best(amount)


def min_coins(amount, coins):
    """Bottom-up table with traceback; returns (count, coins used or None)."""
    best, last = [0] + [float("inf")] * amount, [0] * (amount + 1)
    for a in range(1, amount + 1):
        for c in coins:
            if c <= a and best[a - c] + 1 < best[a]:
                best[a], last[a] = best[a - c] + 1, c
    if best[amount] == float("inf"):
        return best[amount], None
    used, a = [], amount
    while a > 0:
        used.append(last[a])
        a -= last[a]
    return best[amount], used


def weighted_schedule(start, finish, value):
    """Most valuable set of compatible jobs; returns (value, job indices)."""
    order = sorted(range(len(start)), key=lambda j: finish[j])
    ends = [finish[j] for j in order]
    before = [bisect_right(ends, start[j]) for j in order]    # jobs finished by start[j]
    best = [0] * (len(order) + 1)
    for k, j in enumerate(order, start=1):
        best[k] = max(best[k - 1], value[j] + best[before[k - 1]])
    chosen, k = [], len(order)
    while k > 0:
        if best[k] == best[k - 1]:
            k -= 1
        else:
            chosen.append(order[k - 1])
            k = before[k - 1]
    return best[-1], sorted(chosen)


def cut_series(y, beta):
    """Optimal cut of y into constant pieces; returns (costs, first index of each piece)."""
    y = np.asarray(y, dtype=float)
    n = len(y)
    best, start = np.zeros(n + 1), np.zeros(n + 1, dtype=int)
    for j in range(1, n + 1):
        cost = [best[i] + ((y[i:j] - y[i:j].mean()) ** 2).sum() + beta for i in range(j)]
        start[j] = int(np.argmin(cost))
        best[j] = cost[start[j]]
    first, j = [], n
    while j > 0:
        first.insert(0, int(start[j]))
        j = start[j]
    return best[1:], first


def edit_distance(a, b):
    """Fewest insertions, deletions and substitutions that turn a into b."""
    D = np.zeros((len(a) + 1, len(b) + 1), dtype=int)
    D[:, 0], D[0, :] = np.arange(len(a) + 1), np.arange(len(b) + 1)
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            D[i, j] = min(D[i - 1, j - 1] + (a[i - 1] != b[j - 1]), D[i - 1, j] + 1, D[i, j - 1] + 1)
    return int(D[-1, -1])


if __name__ == "__main__":
    counter = [0]
    assert fib_naive(20, counter) == fib_memo(20) == 6765
    print("naive calls for F_20:", counter[0])                 # 2 F_21 - 1 = 21891

    print("6 with coins 1, 3, 4:", min_coins(6, (1, 3, 4)))
    print("60 cents:", min_coins_memo(60, (1, 3, 4)))
    rng = np.random.default_rng(6000)
    for _ in range(200):
        coins = tuple(int(c) for c in rng.choice(np.arange(1, 10), 3, replace=False))
        amount = int(rng.integers(0, 15))
        count, used = min_coins(amount, coins)
        assert count == min_coins_brute(amount, coins) == min_coins_memo(amount, coins)
        assert used is None or sum(used) == amount

    assert weighted_schedule([0, 5, 1], [4, 9, 8], [3, 3, 20]) == (20, [2])
    for _ in range(100):
        s = rng.integers(0, 15, 8)
        f = s + rng.integers(1, 7, 8)
        w = rng.integers(1, 20, 8)
        brute = max(sum(int(w[j]) for j in S) for r in range(9) for S in combinations(range(8), r)
                    if all(f[a] <= s[b] or f[b] <= s[a] for a, b in combinations(S, 2)))
        value, S = weighted_schedule(s.tolist(), f.tolist(), w.tolist())
        assert value == brute == sum(int(w[j]) for j in S)

    print("flat pieces:", cut_series([1, 3, 8, 8, 2], beta=3))   # costs 3 5 8 8 11
    assert edit_distance("GATTACA", "GTTACGA") == 2
    print("all checks passed")
