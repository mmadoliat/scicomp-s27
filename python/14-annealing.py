"""MSSC 6000, Lecture 14: simulated annealing (Python supplement).

The annealing loop, a check of the Boltzmann distribution on six solutions, and
a fair comparison with random restarts on a traveling salesman problem.
Run with:  python 14-annealing.py
"""
import numpy as np


def simulated_anneal(init, score, tweak, rng, temp0, cooling=0.995, max_iter=10_000):
    current = best = init
    value = best_value = score(init)
    temp = temp0
    for _ in range(max_iter):
        candidate = tweak(current, rng)
        new_value = score(candidate)
        worse_by = new_value - value                    # minimization
        if worse_by <= 0 or rng.random() < np.exp(-worse_by / temp):
            current, value = candidate, new_value
        if value < best_value:
            best, best_value = current, value
        temp *= cooling
    return best, best_value


def boltzmann(f, temp):
    w = np.exp(-(f - f.min()) / temp)
    return w / w.sum()


def transition(f, temp):
    """Metropolis transition matrix; the tweak moves left or right on a ring."""
    n = len(f)
    P = np.zeros((n, n))
    for i in range(n):
        for j in ((i + 1) % n, (i - 1) % n):
            P[i, j] = 0.5 * min(1.0, np.exp(-(f[j] - f[i]) / temp))
        P[i, i] = 1 - P[i].sum()
    return P


def two_opt_move(tour, rng):
    i, j = sorted(rng.choice(len(tour), size=2, replace=False))
    new = tour.copy()
    new[i:j + 1] = tour[i:j + 1][::-1]
    return new


def start_temp(start, score, tweak, rng, p0=0.4, n=500):
    """Temperature that accepts a typical worsening with probability p0."""
    base = score(start)
    delta = np.array([score(tweak(start, rng)) - base for _ in range(n)])
    return -delta[delta > 0].mean() / np.log(p0)


if __name__ == "__main__":
    rng = np.random.default_rng(6014)

    # 1. Long-run distribution at a fixed temperature: formula against matrix power
    f = np.array([3.0, 1, 2, 0, 2, 4])
    v = np.full(6, 1 / 6)
    P = transition(f, 1.0)
    for _ in range(500):
        v = v @ P
    assert np.allclose(v, boltzmann(f, 1.0), atol=1e-8)
    print("Boltzmann at T = 1:", v.round(3))

    # 2. Traveling salesman: same budget for annealing and for restarts
    n, budget = 40, 12_000
    xy = np.column_stack([rng.uniform(0, 10, n), rng.uniform(0, 6, n)])
    D = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2))

    def length(tour):
        return D[tour, np.roll(tour, -1)].sum()

    t0 = start_temp(rng.permutation(n), length, two_opt_move, rng)
    alpha = (0.03 / t0) ** (1 / budget)
    sa = [simulated_anneal(rng.permutation(n), length, two_opt_move, rng, t0, alpha, budget)[1]
          for _ in range(6)]
    # a tiny constant temperature turns the same function into hill climbing
    climb = [min(simulated_anneal(rng.permutation(n), length, two_opt_move, rng, 1e-9, 1.0,
                                  budget // 3)[1] for _ in range(3)) for _ in range(6)]
    print(f"T0 = {t0:.2f}, cooling = {alpha:.5f}, {budget} evaluations per run")
    print(f"annealing:  best {min(sa):.2f}  median {np.median(sa):.2f}")
    print(f"3 restarts: best {min(climb):.2f}  median {np.median(climb):.2f}")
