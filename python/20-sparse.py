"""MSSC 6000, Lecture 20: sparse computation and PageRank (Python supplement).

Compressed sparse columns by hand, PageRank by the power method without forming
the dense Google matrix, and a dense check. Run with:  python 20-sparse.py
"""
import numpy as np
from scipy import sparse


def csc_times(A, x):
    """Matrix-vector product that touches every stored entry once (A in CSC format)."""
    y = np.zeros(A.shape[0])
    for j in range(A.shape[1]):
        stored = slice(A.indptr[j], A.indptr[j + 1])      # positions of column j
        y[A.indices[stored]] += A.data[stored] * x[j]
    return y


def pagerank(A, d=0.85, tol=1e-10, max_iter=1000):
    """A[i, j] = 1 if page j links to page i (scipy.sparse, column = source)."""
    n = A.shape[0]
    out = np.asarray(A.sum(axis=0)).ravel()
    P = A @ sparse.diags(np.where(out > 0, 1 / np.maximum(out, 1), 0.0))
    r = np.full(n, 1 / n)
    for k in range(1, max_iter + 1):
        y = d * (P @ r)                       # follow links
        r_new = y + (1 - y.sum()) / n         # dangling pages and random jumps
        change = np.abs(r_new - r).sum()
        r = r_new
        if change < tol:
            break
    return r, change, k


def google_matrix(A, d=0.85):
    """Dense Google matrix, for small webs only."""
    A = A.toarray().astype(float)
    n, out = A.shape[0], A.sum(axis=0)
    S = np.where(out > 0, A / np.where(out > 0, out, 1), 1 / n)
    return d * S + (1 - d) / n


def make_web(links, n):
    """Links are pairs (from, to), pages counted from 1 as in the slides."""
    source, target = np.array(links).T - 1
    return sparse.csc_array((np.ones(len(source)), (target, source)), shape=(n, n))


if __name__ == "__main__":
    # the four-page web of the group activity: 100 surfers, damping 0.8
    web4 = make_web([(1, 2), (1, 3), (2, 3), (3, 1), (3, 4)], 4)
    print("data", web4.data, " indices", web4.indices, " indptr", web4.indptr)
    x = np.array([1.0, 2, 3, 4])
    assert np.allclose(csc_times(web4, x), web4 @ x)
    G = google_matrix(web4, d=0.8)
    r1 = G @ np.full(4, 25.0)
    r2 = G @ r1
    print("iteration 1:", r1.round(6), " iteration 2:", r2.round(6))
    assert np.allclose(r1, [20, 20, 40, 20]) and np.allclose(r2, [25, 17, 33, 25])

    # the eight-page web of the slides
    links = [(1, 2), (1, 3), (2, 3), (3, 1), (3, 4), (4, 3), (4, 8), (5, 3), (5, 6), (6, 5), (7, 1), (7, 3)]
    r, change, k = pagerank(make_web(links, 8))
    print("eight pages:", r.round(3), " iterations:", k)

    # dense oracle on random small webs
    rng = np.random.default_rng(6000)
    worst = 0.0
    for _ in range(100):
        W = sparse.csc_array(rng.binomial(1, 0.03, size=(50, 50)).astype(float))
        values, vectors = np.linalg.eig(google_matrix(W))
        v = np.real(vectors[:, np.argmax(np.real(values))])
        worst = max(worst, np.abs(v / v.sum() - pagerank(W)[0]).max())
    assert worst < 1e-8
    print(f"largest error against numpy.linalg.eig on 100 webs: {worst:.1e}")

    # a larger web: invariants only
    n, m = 200_000, 2_000_000
    source, target = rng.integers(0, int(0.95 * n), m), rng.integers(0, n, m)
    web = sparse.coo_array((np.ones(m), (target, source)), shape=(n, n)).tocsc()
    r, change, k = pagerank(web)
    assert abs(r.sum() - 1) < 1e-10 and r.min() >= 0.15 / n * (1 - 1e-9)
    print(f"{n} pages, {web.nnz} links: {k} iterations, dense storage would need {8 * n**2 / 1e9:.0f} GB")
