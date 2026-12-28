"""MSSC 6000, Lecture 24: forward propagation (Python supplement).

The XOR network computed by hand, the forward pass for a batch, random
initialization, and the encoding of a data record and of a photo as input units.
Rows of X are cases, as in the slides. Run with:  python 24-nn-forward.py
"""
import numpy as np


def relu(z):
    return np.maximum(z, 0.0)


def nn_init(sizes, seed):
    """List of (W, b); W has shape (inputs, units) and sd sqrt(2 / inputs)."""
    rng = np.random.default_rng(seed)
    return [(rng.normal(0.0, np.sqrt(2 / p), size=(p, q)), np.zeros(q))
            for p, q in zip(sizes[:-1], sizes[1:])]


def nn_forward(net, X):
    """Forward pass; rows of X are cases. Returns the output and the cache."""
    A, Z = [X], []
    for l, (W, b) in enumerate(net):
        Z.append(A[-1] @ W + b)                 # b is added to every row
        A.append(relu(Z[-1]) if l < len(net) - 1 else Z[-1])
    return A[-1], (A, Z)


def n_parameters(net):
    return sum(W.size + b.size for W, b in net)


def one_hot(x, levels):
    """One column per level, 1 where x equals the level."""
    return (np.asarray(x)[:, None] == np.asarray(levels)[None, :]).astype(float)


def cyclic(x, period):
    """Two columns, sine and cosine, for a variable that lives on a circle."""
    angle = 2 * np.pi * np.asarray(x, dtype=float) / period
    return np.column_stack([np.sin(angle), np.cos(angle)])


if __name__ == "__main__":
    xor_net = [(np.ones((2, 2)), np.array([0.0, -1.0])),
               (np.array([[1.0], [-2.0]]), np.array([0.0]))]
    corners = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=float)
    print(nn_forward(xor_net, corners)[0].ravel())   # [0. 1. 1. 0.]
    assert np.array_equal(nn_forward(xor_net, corners)[0].ravel(), [0, 1, 1, 0])

    # linear layers collapse into one linear layer
    rng = np.random.default_rng(6000)
    X = rng.normal(size=(5, 2))
    W1, b1, W2, b2 = rng.normal(size=(2, 3)), rng.normal(size=3), rng.normal(size=(3, 1)), rng.normal(size=1)
    assert np.allclose((X @ W1 + b1) @ W2 + b2, X @ (W1 @ W2) + (b1 @ W2 + b2))
    print("two linear layers = one linear layer")

    # a batch gives the same scores as one case at a time
    net = nn_init([4, 16, 8, 3], seed=6000)
    X = rng.normal(size=(20, 4))
    one_by_one = np.vstack([nn_forward(net, X[i:i + 1])[0] for i in range(20)])
    assert np.allclose(nn_forward(net, X)[0], one_by_one)

    # the shared bikes: four columns become seven input units
    temp, hour = np.array([21, 3, 15, -4.0]), [8, 23.5, 0.5, 17]
    weather, holiday = ["clear", "rain", "clear", "snow"], np.array([0, 0, 1, 0.0])
    X_bikes = np.column_stack([(temp - 11) / 9, cyclic(hour, 24),
                               one_hot(weather, ["clear", "rain", "snow"]), holiday])
    print(np.round(X_bikes, 2))
    assert X_bikes.shape == (4, 7)

    # a gray 20 x 30 photo and the hour: 600 scaled pixels and 2 cyclic units
    photo = rng.integers(0, 256, size=(20, 30))
    x_leaf = np.concatenate([photo.ravel() / 255, cyclic([15.5], 24)[0]])
    print("inputs for one leaf photo:", x_leaf.size)
    assert x_leaf.size == 602 and x_leaf[:600].max() <= 1

    # the forest microphones: 39 inputs, hidden layers with 32 and 16 units, 5 species
    print("parameters of the bird network:", n_parameters(nn_init([39, 32, 16, 5], seed=1)))
    assert n_parameters(nn_init([39, 32, 16, 5], seed=1)) == 1893
