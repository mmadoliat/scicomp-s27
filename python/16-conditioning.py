"""MSSC 6000, Lecture 16: conditioning, stability and validation (Python supplement).

Condition numbers by perturbation, residual versus error, a stable quadratic
formula, a recurrence in two directions, the best finite-difference step, and
the convergence-order test. Run with:  python 16-conditioning.py
"""
import math
import numpy as np


def sensitivity(f, x, rel=1e-8, reps=200, seed=6017):
    """Largest observed amplification of a small relative change of x."""
    rng = np.random.default_rng(seed)
    y = f(x)
    return max(abs(f(x * (1 + rel * d)) / y - 1) for d in rng.uniform(-1, 1, reps)) / rel


def hilbert(n):
    return 1 / (np.arange(n)[:, None] + np.arange(n) + 1)


def solve_report(A, b):
    """Solve A x = b and say how far the answer can be trusted."""
    x = np.linalg.solve(A, b)
    residual = np.abs(b - A @ x).sum() / np.abs(b).sum()
    kappa = np.linalg.cond(A, 1)
    bound = kappa * max(residual, np.finfo(float).eps)
    return x, residual, kappa, bound


def quadratic_roots(a, b, c):
    """Real roots; the root of larger absolute value comes first."""
    d = math.sqrt(b * b - 4 * a * c)
    q = -(b + math.copysign(d, b)) / 2
    return q / a, c / q


def integrals_forward(n):
    """I_n = 1 - n I_(n-1): multiplies the error by n in every step."""
    values = [1 - math.exp(-1)]
    for k in range(1, n + 1):
        values.append(1 - k * values[-1])
    return values


def integrals_backward(n, start=40):
    """The same recurrence run backward: divides the error by n."""
    value, values = 0.0, {}
    for k in range(start, 0, -1):
        value = (1 - value) / k
        values[k - 1] = value
    return [values[k] for k in range(n + 1)]


def simpson(f, a, b, n, last_weight=1):
    """Simpson's rule; last_weight = 2 reproduces the bug of case C."""
    w = np.array([1] + [4, 2] * (n // 2 - 1) + [4, last_weight])
    return (b - a) / (3 * n) * np.sum(w * f(np.linspace(a, b, n + 1)))


if __name__ == "__main__":
    print("two labs:", np.linalg.solve([[1, 1], [1, 1.0001]], [2, 2.0001]),
          np.linalg.solve([[1, 1], [1, 1.0001]], [2, 2.0002]))
    print("sensitivity of log at 1.001:", round(sensitivity(math.log, 1.001)))
    assert 900 < sensitivity(math.log, 1.001) < 1010

    for n in (4, 8, 12):
        H = hilbert(n)
        x, residual, kappa, bound = solve_report(H, H.sum(axis=1))
        error = np.abs(x - 1).sum() / n
        print(f"Hilbert n={n:2d}: residual {residual:.1e}  kappa {kappa:.1e}",
              f" error {error:.1e}  bound {bound:.1e}")
        assert residual < 1e-14 and error <= bound

    big, small = quadratic_roots(1, 1e8, 1)
    print("roots of x^2 + 1e8 x + 1:", big, small)
    assert math.isclose(small, -1e-8, rel_tol=1e-14)

    fw, bw = integrals_forward(20), integrals_backward(20)
    print("I_20 forward:", fw[20], " backward:", bw[20], " upper bound:", 1 / 21)
    assert not 0 < fw[20] < 1 / 21 and 0 < bw[20] < 1 / 21

    h = 10.0 ** np.arange(-15, 0.1, 0.25)
    err = np.abs((np.sin(1 + h) - np.sin(1)) / h - np.cos(1))
    print("best forward-difference step:", h[err.argmin()])
    assert 1e-9 < h[err.argmin()] < 1e-7

    for last_weight in (2, 1):
        e = [abs(simpson(np.exp, 0, 1, n, last_weight) - (math.e - 1)) for n in (4, 8, 16, 32)]
        order = [math.log2(p / q) for p, q in zip(e, e[1:])]
        print("last weight", last_weight, "-> observed order", np.round(order, 2))
    assert abs(order[-1] - 4) < 0.05
