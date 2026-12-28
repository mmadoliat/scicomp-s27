"""MSSC 6000, Lecture 21: gradient-based iteration (Python supplement).

Gradient descent with momentum, the step size limit 2 / L, central differences,
a gradient check, and logistic regression compared with scipy.optimize.
Run with:  python 21-gradient.py
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit


def grad_descent(f, grad, x0, step=0.1, momentum=0.0, tol=1e-8, max_iter=1000):
    x = np.array(x0, dtype=float)              # a copy: never change x0
    v = np.zeros_like(x)
    trace = []
    for k in range(max_iter + 1):
        g = grad(x)
        trace.append((k, f(x), np.linalg.norm(g)))
        if trace[-1][2] <= tol or k == max_iter:
            break
        v = momentum * v - step * g
        x = x + v
    return x, np.array(trace)


def num_grad(f, x, h=1e-6):
    """Central differences, one coordinate at a time."""
    x = np.asarray(x, dtype=float)
    g = np.empty_like(x)
    for j in range(x.size):
        e = np.zeros_like(x)
        e[j] = h
        g[j] = (f(x + e) - f(x - e)) / (2 * h)
    return g


def nll(beta, X, y):
    """Mean negative log-likelihood of logistic regression, safe for large eta."""
    eta = X @ beta
    return np.mean(np.logaddexp(0, eta) - y * eta)


def nll_grad(beta, X, y):
    return X.T @ (expit(X @ beta) - y) / len(y)


if __name__ == "__main__":
    # 1. The quadratic of the lecture: eigenvalues 10 and 1, so the limit is 2 / 10
    def q(x):
        return (10 * x[0] ** 2 + x[1] ** 2) / 2

    def dq(x):
        return np.array([10 * x[0], x[1]])

    for step in (0.09, 0.19, 0.205):
        x, trace = grad_descent(q, dq, [4, 20], step=step, tol=0, max_iter=16)
        exact = np.array([4, 20]) * (1 - step * np.array([10, 1])) ** 16
        assert np.allclose(x, exact)                       # theory = computer
        print(f"step {step}: f after 16 steps = {trace[-1, 1]:.2f}")

    # 2. Momentum on an ill-conditioned problem (kappa = 100)
    lam = np.array([100.0, 1.0])
    r = np.sqrt(lam.max() / lam.min())
    _, plain = grad_descent(lambda x: 0.5 * lam @ x**2, lambda x: lam * x, [1, 1],
                            step=2 / lam.sum(), tol=1e-6, max_iter=10_000)
    _, heavy = grad_descent(lambda x: 0.5 * lam @ x**2, lambda x: lam * x, [1, 1],
                            step=4 / (r + 1) ** 2, momentum=((r - 1) / (r + 1)) ** 2,
                            tol=1e-6, max_iter=10_000)
    print(f"kappa = 100: {len(plain) - 1} plain steps, {len(heavy) - 1} with momentum")
    assert len(heavy) < len(plain) / 4

    # 3. Logistic regression: check the gradient, then fit
    rng = np.random.default_rng(6021)
    n = 200
    age, marker = rng.normal(60, 8, n), rng.normal(2, 0.5, n)
    y = rng.binomial(1, expit(-7 + 0.08 * age + 1.2 * marker))
    Z = np.column_stack([np.ones(n), (age - age.mean()) / age.std(),
                         (marker - marker.mean()) / marker.std()])
    beta = rng.normal(size=3)
    a, b = nll_grad(beta, Z, y), num_grad(lambda t: nll(t, Z, y), beta, 1e-5)
    error = np.max(np.abs(a - b) / np.maximum(np.abs(a), np.abs(b)))
    print(f"gradient check, largest relative error: {error:.1e}")
    assert error < 1e-6

    L = np.linalg.eigvalsh(Z.T @ Z / n).max() / 4
    fit, trace = grad_descent(lambda t: nll(t, Z, y), lambda t: nll_grad(t, Z, y),
                              np.zeros(3), step=1 / L, tol=1e-8)
    ref = minimize(nll, np.zeros(3), args=(Z, y), jac=nll_grad, method="BFGS",
                   options={"gtol": 1e-9})
    print(f"{len(trace) - 1} steps, coefficients {fit.round(4)}, scipy {ref.x.round(4)}")
    assert np.allclose(fit, ref.x, atol=1e-5)
