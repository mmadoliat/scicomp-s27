"""MSSC 6000, Lecture 11: backtracking (Python supplement).

n queens as a generator, subset sum with two pruning rules, graph coloring with
k colors and symmetry breaking, and ordering samples on one machine.
Run with:  python 11-backtracking.py
"""
from itertools import combinations, product
import numpy as np


def n_queens(n):
    """Yield every solution; q[r] is the column of the queen in row r."""
    def place(q):
        if len(q) == n:
            yield tuple(q)
            return
        for col in range(n):
            if all(col != c and abs(col - c) != len(q) - r for r, c in enumerate(q)):
                yield from place(q + [col])
    yield from place([])


def subset_sum(x, target, over=True, under=True):
    """All index sets with the given total. The rules assume positive numbers."""
    n, found, nodes = len(x), [], 0
    rest = np.append(np.cumsum(x[::-1])[::-1], 0)          # rest[i] = x[i] + ... + x[n-1]

    def alive(i, s):
        return (not over or s <= target) and (not under or s + rest[i] >= target)

    def visit(i, chosen, s):
        nonlocal nodes
        nodes += 1
        if i == n:
            if s == target:
                found.append(chosen)
            return
        if alive(i + 1, s + x[i]):
            visit(i + 1, chosen + (i,), s + x[i])
        if alive(i + 1, s):
            visit(i + 1, chosen, s)

    visit(0, (), 0)
    return found, nodes


def color_backtrack(adj, k):
    """First valid coloring with at most k colors (or None) and the node count."""
    n, nodes = len(adj), 0

    def paint(col):
        nonlocal nodes
        nodes += 1
        v = len(col)
        if v == n:
            return col
        near = {col[u] for u in range(v) if adj[v][u]}
        for c in range(1, min(k, max(col, default=0) + 1) + 1):    # only one new color
            if c not in near:
                answer = paint(col + [c])
                if answer is not None:
                    return answer
        return None

    return paint([]), nodes


def order_samples(after, first=None):
    """All orders of the samples in which every sample may follow the previous one."""
    found, nodes = [], 0

    def run(p):
        nonlocal nodes
        nodes += 1
        if len(p) == len(after):
            found.append(p)
            return
        for s in (after[p[-1]] if p else first or list(after)):
            if s not in p:
                run(p + s)

    run("")
    return found, nodes


if __name__ == "__main__":
    print(next(n_queens(8)))                      # (0, 4, 7, 5, 2, 6, 1, 3): stops at the first
    print(sum(1 for _ in n_queens(8)))            # 92
    assert [sum(1 for _ in n_queens(n)) for n in range(1, 9)] == [1, 0, 0, 2, 10, 4, 40, 92]

    rng = np.random.default_rng(6000)
    x = rng.choice(np.arange(10, 100), 12, replace=False).tolist()
    target = sum(x[i] for i in (1, 4, 8))
    for data in (x, sorted(x), sorted(x, reverse=True)):
        found, nodes = subset_sum(data, target)
        brute = [S for r in range(13) for S in combinations(range(12), r)
                 if sum(data[i] for i in S) == target]
        assert sorted(found) == sorted(brute)
        print("subset sum:", len(found), "solutions,", nodes, "nodes")
    assert subset_sum([50, 30, -20, 45], 60)[0] == []           # the rules lie for refunds
    assert subset_sum([50, 30, -20, 45], 60, False, False)[0] == [(0, 1, 2)]

    xy = np.array([[2.76, .77], [.78, .93], [2.69, 1.97], [2.86, .29],
                   [1.96, .78], [.18, .13], [2.98, 1.51], [1.64, 1.53]])
    D = np.linalg.norm(xy[:, None] - xy[None], axis=2)
    adj = (D < 1.25) & (D > 0)
    print("3 channels:", color_backtrack(adj, 3), " 2 channels:", color_backtrack(adj, 2))
    for _ in range(30):
        A = np.triu(rng.random((6, 6)) < 0.5, 1)
        A = A | A.T
        for k in range(1, 5):
            col, _ = color_backtrack(A, k)
            brute = any(all(c[i] != c[j] for i, j in zip(*np.nonzero(A)))
                        for c in product(range(k), repeat=6))
            assert (col is not None) == brute

    after = {"A": "CD", "B": "DE", "C": "A", "D": "E", "E": "BD"}
    assert order_samples(after) == (["CADEB"], 23)
    assert order_samples(after, first="AC") == (["CADEB"], 11)
    print("all checks passed")
