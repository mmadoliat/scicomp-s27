"""MSSC 6000, Lecture 1: scientific computing with R (Python supplement).

Nearest-center assignment three ways (loops, one center at a time, broadcasting),
the validation that they agree, and the second-smallest-card activity.
Run with:  python 01-intro.py
"""
import numpy as np


def nearest_one(x, centers):
    """Transparent version: the inner loop is the sum, the outer loop the argmin."""
    best, best_d2 = None, float("inf")
    for j in range(len(centers)):
        d2 = 0.0
        for k in range(len(x)):
            d2 += (x[k] - centers[j][k]) ** 2
        if d2 < best_d2:
            best, best_d2 = j, d2
    return best, best_d2


def nearest_by_column(X, centers):
    """Fill the n x K table one column (one center) at a time, as in the lecture."""
    D = np.zeros((len(X), len(centers)))
    for j, center in enumerate(centers):
        D[:, j] = ((X - center) ** 2).sum(axis=1)
    return D.argmin(axis=1)


def nearest_center(X, centers):
    """Label (0-based) of the nearest center for every row of X."""
    diff = X[:, None, :] - centers[None, :, :]     # n x K x p differences
    return (diff ** 2).sum(axis=2).argmin(axis=1)


def second_smallest(cards):
    """One pass with two boxes: P holds the smallest card, Q the second smallest."""
    P, Q = cards[0], float("inf")
    for v in cards[1:]:
        if v < P:
            P, Q = v, P
        elif v < Q:
            Q = v
    return Q


if __name__ == "__main__":
    X = np.array([[2, 5], [5, 1]])
    centers = np.array([[0, 0], [4, 4], [1, 8], [6, 1]])
    print(nearest_center(X, centers))                  # [1 3], that is B and D
    assert nearest_one([2, 5], centers[:3]) == (1, 5)  # the hand result: station B, d2 = 5

    rng = np.random.default_rng(6000)
    for _ in range(300):                               # vary n, K and p, not only the points
        n, K, p = rng.integers(1, 31), rng.integers(1, 9), rng.integers(1, 6)
        X, C = rng.normal(size=(n, p)), rng.normal(size=(K, p))
        loop = np.array([nearest_one(x, C)[0] for x in X])
        assert np.array_equal(loop, nearest_by_column(X, C))
        assert np.array_equal(loop, nearest_center(X, C))
    print("three implementations agreed on 300 random problems")

    # NumPy refuses a shape that does not fit; R would recycle silently
    try:
        np.zeros((3, 2)) - np.array([1, 2, 3])
    except ValueError as err:
        print("NumPy says:", err)

    for _ in range(1000):
        cards = rng.integers(1, 21, size=7).tolist()
        assert second_smallest(cards) == sorted(cards)[1]
    print("second_smallest matched sorting on 1000 random hands")
