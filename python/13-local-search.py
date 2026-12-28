"""MSSC 6000, Lecture 13: local search and hill climbing (Python supplement).

Stochastic hill climbing with random restarts, two-opt for the traveling
salesman problem, a check against brute force, the minimum spanning tree bound,
and a connectivity check for tweak functions.
Run with:  python 13-local-search.py
"""
from itertools import permutations, product
import numpy as np


def hill_climb(init, score, tweak, rng, max_iter=1000):
    current, value = init, score(init)                 # minimization
    for _ in range(max_iter):
        candidate = tweak(current, rng)
        new_value = score(candidate)
        if new_value <= value:
            current, value = candidate, new_value
    return current, value


def two_opt_move(tour, rng):
    i, j = sorted(rng.choice(len(tour), size=2, replace=False))
    new = tour.copy()                                  # do not change the caller's tour
    new[i:j + 1] = tour[i:j + 1][::-1]
    return new


def tour_length(tour, D):
    """Length of the closed tour; np.roll(tour, -1) is the vector of next cities."""
    return D[tour, np.roll(tour, -1)].sum()


def random_restart(n_starts, new_start, score, tweak, rng, max_iter=1000):
    """Best of several hill climbs, together with all the final values."""
    runs = [hill_climb(new_start(), score, tweak, rng, max_iter) for _ in range(n_starts)]
    values = np.array([value for _, value in runs])
    return runs[int(values.argmin())][0], values.min(), values


def distances(xy):
    return np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2))


def mst_length(D):
    """Prim's greedy algorithm: a lower bound for every tour."""
    inside, outside, total = [0], list(range(1, len(D))), 0.0
    while outside:
        nearest = D[np.ix_(inside, outside)].min(axis=0)
        k = int(nearest.argmin())
        total += nearest[k]
        inside.append(outside.pop(k))
    return total


def count_parts(states, one_tweak):
    """Number of connected parts of the search space under a tweak."""
    part = np.arange(len(states))
    for a, b in product(range(len(states)), repeat=2):
        if one_tweak(states[a], states[b]):
            part[part == part[b]] = part[a]
    return len(set(part))


if __name__ == "__main__":
    rng = np.random.default_rng(6000)

    # 1. Small instances: compare with brute force
    solved = 0
    for _ in range(20):
        D = distances(rng.uniform(size=(7, 2)))
        exact = min(tour_length(np.array((0,) + p), D) for p in permutations(range(1, 7)))
        _, best, _ = random_restart(10, lambda: rng.permutation(7),
                                    lambda t: tour_length(t, D), two_opt_move, rng, 200)
        assert best >= exact - 1e-12
        solved += np.isclose(best, exact)
    print(f"exact optimum found in {solved} of 20 instances with 7 cities")
    assert solved == 20

    # 2. The drone problem: 40 sensors, no known optimum, but a bound
    xy = np.column_stack([rng.uniform(0, 10, 40), rng.uniform(0, 6, 40)])
    D = distances(xy)
    tour, best, values = random_restart(20, lambda: rng.permutation(40),
                                        lambda t: tour_length(t, D), two_opt_move, rng, 4000)
    bound = mst_length(D)
    assert sorted(tour) == list(range(40)) and bound <= best
    print(f"best of 20 starts {best:.2f}, median {np.median(values):.2f}, "
          f"tree bound {bound:.2f}: at most {100 * (best / bound - 1):.0f}% above the optimum")

    # 3. Which tweak can reach every assignment of 4 patients to 2 arms?
    states = [np.array(s) for s in product([0, 1], repeat=4)]
    swap = count_parts(states, lambda a, b: (a != b).sum() == 2 and a.sum() == b.sum())
    move = count_parts(states, lambda a, b: (a != b).sum() == 1)
    assert (swap, move) == (5, 1)
    print("parts under swaps:", swap, "  under single moves:", move)
