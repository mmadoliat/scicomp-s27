"""MSSC 6000, Lecture 19: compiled code (Python supplement to the Rcpp lecture).

A loop that cannot be vectorized (battery), edit distance with one row of memory,
the shared-memory trap, and a good algorithm against a fast language.
NumPy and SciPy play the role of the compiled code. Run with:  python 19-rcpp.py
"""
import timeit
import numpy as np
from scipy.spatial.distance import cdist


def battery(net, capacity):
    """Energy bought from the grid; every step needs the previous charge."""
    charge = missing = 0.0
    for e in net:
        charge = min(charge + e, capacity)
        if charge < 0:
            missing -= charge
            charge = 0.0
    return missing


def edit_distance(a, b):
    """Edit distance with one row of memory."""
    row = list(range(len(b) + 1))
    for i, ca in enumerate(a, start=1):
        diag, row[0] = row[0], i
        for j, cb in enumerate(b, start=1):
            up = row[j]
            row[j] = min(up + 1, row[j - 1] + 1, diag + (ca != cb))
            diag = up
    return row[-1]


def edit_distance_table(a, b):
    """Reference: the full table, exactly as in the recurrence."""
    D = np.zeros((len(a) + 1, len(b) + 1), dtype=int)
    D[:, 0], D[0, :] = range(len(a) + 1), range(len(b) + 1)
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            D[i, j] = min(D[i - 1, j] + 1, D[i, j - 1] + 1, D[i - 1, j - 1] + (a[i - 1] != b[j - 1]))
    return D[-1, -1]


def double_in_place(v):
    """Changes the caller's array: NumPy arrays are shared, like Rcpp vectors."""
    v *= 2
    return v


def double_safe(v):
    w = v.copy()
    w *= 2
    return w


def trail_mean(x, k):
    """Corrected function of the group activity."""
    out = np.full(len(x), np.nan)
    total = 0.0
    for i, v in enumerate(x):
        total += v
        if i >= k:
            total -= x[i - k]
        if i >= k - 1:
            out[i] = total / k
    return out


def inversions_all_pairs(x):
    """O(n^2), but every row of comparisons runs in compiled code."""
    return sum(int(np.count_nonzero(x[i] > x[i + 1:])) for i in range(len(x) - 1))


def inversions(x):
    """O(n log n): count inside the halves, then across the sorted halves."""
    n = len(x)
    if n <= 64:
        return inversions_all_pairs(x), np.sort(x)
    left, a = inversions(x[: n // 2])
    right, b = inversions(x[n // 2:])
    across = int(np.sum(len(a) - np.searchsorted(a, b, side="right")))
    return left + right + across, np.sort(np.concatenate([a, b]))


if __name__ == "__main__":
    rng = np.random.default_rng(6019)

    net = rng.normal(0.0, 0.02, size=50_000)
    need = [battery(net, c) for c in (0, 1, 5, 20)]
    print("bought from the grid for growing batteries:", np.round(need, 1))
    assert all(p >= q for p, q in zip(need, need[1:]))        # a larger battery never hurts

    assert edit_distance("kitten", "sitting") == 3 and edit_distance("", "abc") == 3
    for _ in range(200):                                      # against the full table
        a, b = ("".join(rng.choice(list("ACGT"), rng.integers(0, 9))) for _ in range(2))
        assert edit_distance(a, b) == edit_distance_table(a, b)
    print("one-row edit distance matches the full table on 200 random pairs")

    x = np.array([1.0, 2.0, 3.0])
    double_safe(x)
    assert x.tolist() == [1, 2, 3]
    double_in_place(x)
    print("after double_in_place(x), x =", x)                 # the caller's data changed
    assert x.tolist() == [2, 4, 6]

    x = np.array([2.0, 4.0, 9.0, 3.0])
    print("trailing means:", trail_mean(x, 2))
    assert np.allclose(trail_mean(x, 2)[1:], [3, 6.5, 6])

    X = rng.normal(size=(400, 5))
    loop = lambda: [[np.sqrt(((p - q) ** 2).sum()) for q in X[:40]] for p in X[:40]]
    assert np.allclose(loop(), cdist(X[:40], X[:40]))
    print(f"40 points, Python loops: {min(timeit.repeat(loop, number=1, repeat=3)):.4f} s;",
          f"400 points, compiled cdist: {min(timeit.repeat(lambda: cdist(X, X), number=1, repeat=3)):.4f} s")

    for n in (1_000, 8_000, 64_000):
        z = rng.normal(size=n)
        fast, slow = inversions(z)[0], inversions_all_pairs(z)
        assert fast == slow
        t1 = min(timeit.repeat(lambda: inversions_all_pairs(z), number=1, repeat=1))
        t2 = min(timeit.repeat(lambda: inversions(z), number=1, repeat=1))
        print(f"n = {n:6d}: all pairs {t1:.3f} s, divide and conquer {t2:.3f} s")
