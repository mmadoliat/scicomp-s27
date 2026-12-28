"""MSSC 6000, Lecture 26: backpropagation (Python supplement).

Loss and gradient of a fully connected ReLU network, checked by hand
computations, then trained on two spirals. Run with:  python 26-backprop.py
"""
import numpy as np
from scipy.special import logsumexp, softmax as sp_softmax


def relu(z):
    return np.maximum(z, 0.0)


def softmax(Z):
    return sp_softmax(Z, axis=1)


def nn_init(sizes, seed):
    rng = np.random.default_rng(seed)
    return [(rng.normal(0.0, np.sqrt(2 / p), size=(p, q)), np.zeros(q))
            for p, q in zip(sizes[:-1], sizes[1:])]


def nn_forward(net, X):
    A, Z = [X], []
    for l, (W, b) in enumerate(net):
        Z.append(A[-1] @ W + b)
        A.append(relu(Z[-1]) if l < len(net) - 1 else Z[-1])
    return A[-1], (A, Z)


def nn_backprop(net, X, y):
    """Cross-entropy loss and gradients; rows of X are cases, y holds 0, ..., K-1."""
    out, (A, Z) = nn_forward(net, X)
    n = len(y)
    P = softmax(out)
    loss = np.mean(logsumexp(out, axis=1) - out[np.arange(n), y])
    D = (P - np.eye(out.shape[1])[y]) / n
    grads = [None] * len(net)
    for l in reversed(range(len(net))):
        grads[l] = (A[l].T @ D, D.sum(axis=0))
        if l > 0:
            D = (D @ net[l][0].T) * (Z[l - 1] > 0)
    return loss, grads


def one_case_mse(net, x, y):
    """Gradients of (y_hat - y)^2 for one case: the computation on the slides."""
    out, (A, Z) = nn_forward(net, np.array([x], dtype=float))
    D, grads = 2 * (out - y), []
    for l in reversed(range(len(net))):
        grads.insert(0, (A[l].T @ D, D.sum(axis=0)))
        if l > 0:
            D = (D @ net[l][0].T) * (Z[l - 1] > 0)
    return grads


def make_spirals(n, seed, sd=0.06):
    rng = np.random.default_rng(seed)
    y = np.arange(n) % 2
    r = np.sqrt(rng.uniform(0.02, 1, size=n))
    angle = 2.5 * np.pi * r + np.pi * y
    X = r[:, None] * np.column_stack([np.cos(angle), np.sin(angle)])
    return X + rng.normal(0, sd, size=(n, 2)), y


if __name__ == "__main__":
    # the hand computation: catalyst network, x = (1, 1), target 1
    xor_net = [(np.ones((2, 2)), np.array([0.0, -1.0])),
               (np.array([[1.0], [-2.0]]), np.array([0.0]))]
    (dW1, db1), (dW2, db2) = one_case_mse(xor_net, [1, 1], 1.0)
    assert np.array_equal(dW1, [[-2, 4], [-2, 4]]) and np.array_equal(db1, [-2, 4])
    assert np.array_equal(dW2.ravel(), [-4, -2]) and db2[0] == -2

    # the group activity: x = (2, 1), target 0
    tiny = [(np.array([[1.0, -1.0], [0.0, 1.0]]), np.array([1.0, 0.0])),
            (np.array([[1.0], [2.0]]), np.array([-1.0]))]
    (dW1, db1), (dW2, db2) = one_case_mse(tiny, [2, 1], 0.0)
    print("activity: dW1 =", dW1.tolist(), " dW2 =", dW2.ravel().tolist())
    assert np.array_equal(dW1, [[8, 0], [4, 0]]) and np.array_equal(dW2.ravel(), [12, 0])

    # full-batch training on the spirals
    X, y = make_spirals(300, seed=6026)
    X_new, y_new = make_spirals(1000, seed=6027)
    net = nn_init([2, 16, 16, 2], seed=6026)
    first = nn_backprop(net, X, y)[0]
    for _ in range(2000):
        _, grads = nn_backprop(net, X, y)
        net = [(W - 0.5 * dW, b - 0.5 * db) for (W, b), (dW, db) in zip(net, grads)]
    last = nn_backprop(net, X, y)[0]
    accuracy = np.mean(nn_forward(net, X_new)[0].argmax(axis=1) == y_new)
    print(f"loss {first:.3f} -> {last:.4f}, accuracy on new cases {accuracy:.3f}")
    assert last < 0.05 * first and accuracy > 0.9
