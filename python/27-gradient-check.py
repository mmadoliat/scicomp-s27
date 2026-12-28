"""MSSC 6000, Lecture 27: gradient checking and mini-batch training.

Central differences with a relative error per block, a planted bug, and
mini-batch gradient descent with decay. Run with:  python 27-gradient-check.py
"""
import numpy as np
from scipy.special import logsumexp, softmax


def nn_init(sizes, seed):
    rng = np.random.default_rng(seed)
    return [(rng.normal(0.0, np.sqrt(2 / p), size=(p, q)), np.zeros(q))
            for p, q in zip(sizes[:-1], sizes[1:])]


def nn_forward(net, X):
    A, Z = [X], []
    for l, (W, b) in enumerate(net):
        Z.append(A[-1] @ W + b)
        A.append(np.maximum(Z[-1], 0.0) if l < len(net) - 1 else Z[-1])
    return A[-1], (A, Z)


def nn_backprop(net, X, y, gate=True):
    """Cross-entropy loss and gradients. gate=False plants a bug: no ReLU gate."""
    out, (A, Z) = nn_forward(net, X)
    n = len(y)
    loss = np.mean(logsumexp(out, axis=1) - out[np.arange(n), y])
    D = (softmax(out, axis=1) - np.eye(out.shape[1])[y]) / n
    grads = [None] * len(net)
    for l in reversed(range(len(net))):
        grads[l] = (A[l].T @ D, D.sum(axis=0))
        if l > 0:
            D = D @ net[l][0].T
            if gate:
                D = D * (Z[l - 1] > 0)
    return loss, grads


def grad_check(net, X, y, h=1e-5, backprop=nn_backprop):
    """Relative error |g - g_num| / (|g| + |g_num|) for every W and b."""
    _, grads = backprop(net, X, y)
    report = {}
    for l, layer in enumerate(net):
        for name, theta, g in zip("Wb", layer, grads[l]):
            g_num = np.zeros_like(theta)
            for i in np.ndindex(theta.shape):
                old = theta[i]
                theta[i] = old + h
                up = nn_backprop(net, X, y)[0]
                theta[i] = old - h
                down = nn_backprop(net, X, y)[0]
                theta[i] = old                       # restore the parameter
                g_num[i] = (up - down) / (2 * h)
            size = np.linalg.norm(g) + np.linalg.norm(g_num)
            report[f"{name}{l + 1}"] = np.linalg.norm(g - g_num) / size if size > 0 else 0.0
    return report


def nn_train(net, X, y, step, epochs, batch_size, seed, decay=0.0):
    """Mini-batch gradient descent; returns the network and the loss per epoch."""
    rng = np.random.default_rng(seed)
    trace = []
    for e in range(epochs):
        order = rng.permutation(len(y))                      # shuffle
        for k in range(0, len(y), batch_size):
            i = order[k:k + batch_size]
            _, grads = nn_backprop(net, X[i], y[i])
            net = [(W - step / (1 + decay * e) * dW, b - step / (1 + decay * e) * db)
                   for (W, b), (dW, db) in zip(net, grads)]
        trace.append(nn_backprop(net, X, y)[0])
    return net, trace


def make_spirals(n, seed, sd=0.06):
    rng = np.random.default_rng(seed)
    y = np.arange(n) % 2
    r = np.sqrt(rng.uniform(0.02, 1, size=n))
    angle = 2.5 * np.pi * r + np.pi * y
    X = r[:, None] * np.column_stack([np.cos(angle), np.sin(angle)])
    return X + rng.normal(0, sd, size=(n, 2)), y


if __name__ == "__main__":
    rng = np.random.default_rng(6027)
    X8, y8 = rng.normal(size=(8, 3)), np.array([0, 1, 2, 0, 1, 2, 0, 1])
    small = [(W, rng.normal(0, 0.1, size=b.shape)) for W, b in nn_init([3, 6, 5, 3], seed=5)]
    right = grad_check(small, X8, y8)
    wrong = grad_check(small, X8, y8, backprop=lambda *a: nn_backprop(*a, gate=False))
    print("correct :", {k: f"{v:.0e}" for k, v in right.items()})
    print("no gate :", {k: f"{v:.0e}" for k, v in wrong.items()})
    assert max(right.values()) < 1e-7
    assert max(wrong["W3"], wrong["b3"]) < 1e-7 and min(wrong["W1"], wrong["W2"]) > 1e-3

    X, y = make_spirals(300, seed=6026)
    start = nn_init([2, 16, 16, 2], seed=6027)
    net, trace = nn_train(start, X, y, step=0.3, epochs=100, batch_size=25, seed=1)
    again = nn_train(start, X, y, step=0.3, epochs=100, batch_size=25, seed=1)[1]
    accuracy = np.mean(nn_forward(net, X)[0].argmax(axis=1) == y)
    print(f"loss after 1 and 100 epochs: {trace[0]:.3f}, {trace[-1]:.4f}; accuracy {accuracy:.3f}")
    assert trace == again                                    # same seed, same run
    assert trace[-1] < 0.1 and accuracy > 0.95
