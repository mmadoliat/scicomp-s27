"""MSSC 6000, Lecture 25: loss functions and reverse-mode differentiation.

Stable softmax and cross-entropy, and a tiny automatic differentiator that
records every operation on a tape. Run with:  python 25-loss-graphs.py
"""
import math
import numpy as np


def softmax(Z):
    """Row-wise softmax; subtracting the row maximum prevents overflow."""
    Z = np.atleast_2d(np.asarray(Z, dtype=float))
    E = np.exp(Z - Z.max(axis=1, keepdims=True))
    return E / E.sum(axis=1, keepdims=True)


def cross_entropy_scores(Z, y):
    """Mean cross-entropy computed from scores with the log-sum-exp trick."""
    Z = np.atleast_2d(np.asarray(Z, dtype=float))
    m = Z.max(axis=1)
    log_sum_exp = m + np.log(np.exp(Z - m[:, None]).sum(axis=1))
    return float(np.mean(log_sum_exp - Z[np.arange(len(Z)), y]))


class Node:
    tape = []
    def __init__(self, value, parents=(), local=()):
        self.value, self.parents, self.local, self.grad = value, parents, local, 0.0
        Node.tape.append(self)
    def __add__(self, other):
        return Node(self.value + other.value, (self, other), (1.0, 1.0))
    def __mul__(self, other):
        return Node(self.value * other.value, (self, other), (other.value, self.value))

def backward(out):
    out.grad = 1.0
    for nd in reversed(Node.tape):
        for parent, local in zip(nd.parents, nd.local):
            parent.grad += nd.grad * local          # add over the paths


def node_relu(a):
    return Node(max(a.value, 0.0), (a,), (float(a.value > 0),))


def slide_example(w, b, x=2.0, y=5.0):
    """L = (relu(w x + b) - y)^2 + w^2 / 2 and its two derivatives."""
    Node.tape = []
    w, b = Node(w), Node(b)
    r = node_relu(w * Node(x) + b) + Node(-y)
    L = r * r + Node(0.5) * w * w
    backward(L)
    return L.value, w.grad, b.grad


def activity(a, b, c):
    """L = relu(a b + c) (a - c) and its three derivatives."""
    Node.tape = []
    a, b, c = Node(a), Node(b), Node(c)
    L = node_relu(a * b + c) * (a + Node(-1.0) * c)
    backward(L)
    return L.value, a.grad, b.grad, c.grad


if __name__ == "__main__":
    print("softmax:", softmax([2, 1, -1]).round(4))
    assert np.allclose(softmax([1000, 999, 0]), softmax([1, 0, -999]))
    assert cross_entropy_scores([0, 800], [0]) == 800.0
    assert math.isclose(cross_entropy_scores([0, 0, 0], [1]), math.log(3))

    print("slide example (L, dL/dw, dL/db):", slide_example(1.0, 1.0))
    assert slide_example(1.0, 1.0) == (4.5, -7.0, -4.0)
    assert slide_example(1.0, -3.0) == (25.5, 1.0, 0.0)      # closed gate

    print("activity (L, a, b, c):", activity(2.0, 3.0, -1.0))
    assert activity(2.0, 3.0, -1.0) == (15.0, 14.0, 6.0, -2.0)
    assert activity(2.0, -2.0, -1.0) == (0.0, 0.0, 0.0, 0.0)

    # forward against reverse mode for a chain of Jacobians: count multiplications
    p, h1, h2, m = 1000, 100, 100, 1
    print("forward:", h2 * h1 * p + m * h2 * p, " reverse:", m * h2 * h1 + m * h1 * p)
