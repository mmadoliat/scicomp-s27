"""MSSC 6000, Lecture 18: vectorization, benchmarking and profiling (Python supplement).

Pairwise distances with loops, linear algebra and SciPy; nearest neighbors in
blocks; Amdahl's law; a small profile. Run with:  python 18-profiling.py
"""
import cProfile
import io
import pstats
import timeit
import numpy as np
from scipy.spatial.distance import cdist


def dist_loop(X):
    """Reference: two interpreted loops."""
    n = len(X)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            D[i, j] = np.sqrt(np.sum((X[i] - X[j]) ** 2))
    return D


def pairwise_dist(X):
    """All distances between rows: linear algebra instead of two loops."""
    X = X - X.mean(axis=0)                      # centering avoids cancellation
    s = (X**2).sum(axis=1)
    D2 = s[:, None] + s[None, :] - 2 * X @ X.T
    np.fill_diagonal(D2, 0)
    return np.sqrt(np.maximum(D2, 0))


def nearest_blocked(X, block=500):
    """Index of the nearest other point, with memory for one block only."""
    n = len(X)
    s = (X**2).sum(axis=1)
    nn = np.empty(n, dtype=int)
    for start in range(0, n, block):
        i = np.arange(start, min(start + block, n))
        D2 = s[i, None] + s[None, :] - 2 * X[i] @ X.T
        D2[np.arange(len(i)), i] = np.inf       # a point is not its own neighbor
        nn[i] = D2.argmin(axis=1)
    return nn


def amdahl(f, s):
    """Overall speedup if a fraction f of the time becomes s times faster."""
    return 1 / ((1 - f) + f / s)


def report(X):
    """Small program to profile: two versions of the same step."""
    return dist_loop(X).max(), pairwise_dist(X).max()


if __name__ == "__main__":
    rng = np.random.default_rng(6018)
    X = rng.normal(size=(300, 5)) + 1e4
    D = pairwise_dist(X)
    assert np.allclose(D, dist_loop(X), atol=1e-9) and np.allclose(D, cdist(X, X), atol=1e-9)
    print("three implementations agree:", D.shape)

    for name, f in [("loops", dist_loop), ("linear algebra", pairwise_dist),
                    ("scipy cdist", lambda Z: cdist(Z, Z))]:
        print(f"{name:15s} {min(timeit.repeat(lambda: f(X), number=1, repeat=3)):.5f} s")

    np.fill_diagonal(D, np.inf)
    for block in (1, 64, 1000):
        assert np.array_equal(nearest_blocked(X - X.mean(axis=0), block), D.argmin(axis=1))
    print("nearest neighbors in blocks match the full matrix")

    time = np.array([30, 110, 40, 20])          # the group activity
    faster = np.array([6, 20, 4, 10])
    speedup = [amdahl(t / time.sum(), s) for t, s in zip(time, faster)]
    print("overall speedup of each fix alone:", np.round(speedup, 2))
    assert np.allclose(np.round(speedup, 2), [1.14, 2.09, 1.18, 1.10])

    pr = cProfile.Profile()
    pr.runcall(report, X)
    out = io.StringIO()
    pstats.Stats(pr, stream=out).sort_stats("cumulative").print_stats(4)
    print("\n".join(out.getvalue().splitlines()[-8:]))
