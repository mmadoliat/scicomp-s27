"""MSSC 6000, Lecture 23: diagnostic visualization (Python supplement).

Convergence rates from traces, quantile bands over many annealing runs, and a
gradient check that unmasks a wrong gradient. Text output only, so that the
script needs nothing but numpy. Run with:  python 23-diagnostics.py
"""
import numpy as np


def quantile_band(runs, probs=(0.1, 0.5, 0.9)):
    """runs: one row per run, one column per iteration. Returns one row per quantile."""
    return np.quantile(np.asarray(runs), probs, axis=0)


def convergence_rate(value, skip=20):
    """Factor per iteration, from the slope of log10(value)."""
    value = np.asarray(value, dtype=float)
    k = np.arange(len(value))[skip:]
    slope, _ = np.polyfit(k, np.log10(value[skip:]), 1)
    return 10 ** slope

# with matplotlib:
# ax.fill_between(k, band[0], band[2], alpha=0.3); ax.plot(k, band[1]); ax.set_yscale("log")


def grad_descent(f, grad, x0, step=0.1, momentum=0.0, max_iter=100):
    """Gradient descent with momentum; returns the solution and the trace of f."""
    x, v = np.array(x0, dtype=float), np.zeros(len(x0))
    trace = [f(x)]
    for _ in range(max_iter):
        v = momentum * v - step * grad(x)
        x = x + v
        trace.append(f(x))
    return x, np.array(trace)


def num_grad(f, x, h=1e-6):
    """Central finite differences."""
    x = np.asarray(x, dtype=float)
    return np.array([(f(x + h * e) - f(x - h * e)) / (2 * h) for e in np.eye(len(x))])


def bumpy(x):
    return np.sum(x**2 + 10 * (1 - np.cos(2 * np.pi * x)))


def anneal(move, rng, cooling=0.995, temp=20.0, max_iter=1500):
    """Best value so far, after each iteration of simulated annealing."""
    x = rng.uniform(-4, 4, 2)
    fx = bumpy(x)
    best, trace = fx, np.empty(max_iter)
    for k in range(max_iter):
        y = x + rng.normal(0, move, 2)
        fy = bumpy(y)
        if fy < fx or rng.random() < np.exp((fx - fy) / temp):
            x, fx = y, fy
        best = min(best, fx)
        trace[k] = best
        temp *= cooling
    return trace


if __name__ == "__main__":
    # 1. the slope of the trace is the convergence rate
    kappa = 20.0
    f = lambda x: (x[0] ** 2 + kappa * x[1] ** 2) / 2
    g = lambda x: np.array([x[0], kappa * x[1]])
    _, trace = grad_descent(f, g, [4, 2], step=2 / (1 + kappa), max_iter=120)
    rate, theory = convergence_rate(trace), ((kappa - 1) / (kappa + 1)) ** 2
    print(f"rate: measured {rate:.4f}, theory {theory:.4f}")
    assert abs(rate - theory) < 1e-3

    # 2. a wrong gradient: the trace is flat, but not at the minimum
    wrong = lambda x: g(x) - np.array([np.sqrt(0.1), 0])
    _, bad = grad_descent(f, wrong, [4, 2], step=0.09)
    x = np.array([1.0, -0.5])
    print(f"wrong gradient: final value {bad[-1]:.3f}, "
          f"gradient check {np.abs(wrong(x) - num_grad(f, x)).max():.3f} "
          f"(correct gradient: {np.abs(g(x) - num_grad(f, x)).max():.1e})")
    assert np.abs(g(x) - num_grad(f, x)).max() < 1e-6 < np.abs(wrong(x) - num_grad(f, x)).max()

    # 3. many runs instead of one: median and 10% to 90% band
    rng = np.random.default_rng(6000)
    runs = {move: np.array([anneal(move, rng) for _ in range(30)]) for move in (0.35, 0.5)}
    print("move   iteration   q10     median  q90")
    for move, R in runs.items():
        band = quantile_band(R)
        assert np.all(band[0] <= band[1]) and np.all(band[1] <= band[2])
        assert np.all(np.diff(R, axis=1) <= 0)           # "best so far" never increases
        for k in (99, 499, 1499):
            print(f"{move:4.2f} {k + 1:9d} {band[0, k]:9.3f} {band[1, k]:8.3f} {band[2, k]:7.3f}")
        print(f"     solved (below 0.5): {np.mean(R[:, -1] < 0.5):.2f}")
