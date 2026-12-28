"""MSSC 6000, Lecture 8: divide and conquer (Python supplement).

Merge sort with inversion counting, Kendall's tau in O(n log n), the maximum
run (maximum subarray) and the closest pair of points, each checked against a
brute-force oracle. Run with:  python 08-divide-conquer.py
"""
import time
import numpy as np
from scipy.spatial.distance import pdist
from scipy.stats import kendalltau


def sort_count(x):
    """Return (sorted list, number of inversions) in O(n log n)."""
    if len(x) <= 1:
        return list(x), 0
    m = len(x) // 2
    (left, a), (right, b) = sort_count(x[:m]), sort_count(x[m:])
    out, count, i = [], a + b, 0
    for r in right:
        while i < m and left[i] <= r:             # left values that go first
            out.append(left[i]); i += 1
        out.append(r); count += m - i             # r jumps over the rest of left
    return out + left[i:], count


def kendall_fast(x, y):
    """Kendall's tau without ties: 1 - 4 I / (n (n - 1))."""
    n = len(x)
    inversions = sort_count(np.asarray(y)[np.argsort(x)].tolist())[1]
    return 1 - 4 * inversions / (n * (n - 1))


def max_run(x):
    """Largest sum of consecutive values (at least one value)."""
    n = len(x)
    if n == 1:
        return x[0]
    m = n // 2
    crossing = max(np.cumsum(x[:m][::-1])) + max(np.cumsum(x[m:]))
    return max(max_run(x[:m]), max_run(x[m:]), crossing)


def closest(X):
    """Smallest distance; the rows of X must be sorted by the first column."""
    n = len(X)
    if n <= 3:
        return pdist(X).min()
    m = n // 2
    d = min(closest(X[:m]), closest(X[m:]))
    S = X[np.abs(X[:, 0] - X[m - 1, 0]) < d]
    S = S[np.argsort(S[:, 1])]
    for lag in range(1, min(8, len(S))):          # the next seven points in y order
        d = min(d, np.sqrt(((S[lag:] - S[:-lag]) ** 2).sum(axis=1)).min())
    return d


def T(n):
    """T(n) = 2 T(n/2) + n with T(1) = 0, for powers of two."""
    return 0 if n == 1 else 2 * T(n // 2) + n


if __name__ == "__main__":
    print(sort_count([8, 3, 2, 9, 7, 1, 5, 4]))       # ([1, 2, 3, 4, 5, 7, 8, 9], 17)
    print("T(8) =", T(8))                             # 24
    assert all(T(2**k) == k * 2**k for k in range(15))

    rng = np.random.default_rng(6008)
    for _ in range(300):
        x = rng.integers(-9, 10, size=rng.integers(1, 20)).tolist()
        n = len(x)
        values, inversions = sort_count(x)
        assert values == sorted(x)
        assert inversions == sum(x[i] > x[j] for i in range(n) for j in range(i + 1, n))
        assert max_run(x) == max(sum(x[i:j]) for i in range(n) for j in range(i + 1, n + 1))
        X = rng.random((n + 1, 2))
        assert np.isclose(closest(X[np.argsort(X[:, 0])]), pdist(X).min())
    print("sorting, inversions, maximum run and closest pair match brute force")

    x = rng.normal(size=100_000)
    y = x + rng.normal(size=100_000)
    start = time.perf_counter()
    tau = kendall_fast(x, y)
    print(f"tau = {tau:.4f} for n = 100,000 in {time.perf_counter() - start:.2f} s")
    assert np.isclose(tau, kendalltau(x, y).statistic)
