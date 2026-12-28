"""MSSC 6000, Lecture 28: validation, imbalance and usefulness (Python supplement).

Stratified split, confusion matrix, precision-recall curve in one pass, a
threshold chosen from costs, two leakage experiments, and intervals for recall.
Run with:  python 28-validation.py
"""
import numpy as np
from scipy.stats import beta


def stratified_split(y, prop=0.8, rng=None):
    """Row numbers of the first part, with the same share of every class."""
    rng = np.random.default_rng() if rng is None else rng
    y = np.asarray(y)
    keep = []
    for label in np.unique(y):
        rows = np.flatnonzero(y == label)
        keep.append(rng.choice(rows, size=round(prop * len(rows)), replace=False))
    return np.sort(np.concatenate(keep))


def confusion(truth, pred):
    """2 x 2 counts: rows are the truth (0, 1), columns the prediction (0, 1)."""
    m = np.zeros((2, 2), dtype=int)
    np.add.at(m, (np.asarray(truth, int), np.asarray(pred, int)), 1)
    return m


def class_metrics(truth, pred):
    """Accuracy, recall, specificity and precision; nan when a rate is 0/0."""
    (tn, fp), (fn, tp) = confusion(truth, pred)
    ratio = lambda a, b: float(a / b) if b > 0 else float("nan")
    return {"accuracy": float((tp + tn) / (tp + tn + fp + fn)), "recall": ratio(tp, tp + fn),
            "specificity": ratio(tn, tn + fp), "precision": ratio(tp, tp + fp)}


def pr_curve(score, truth):
    """Precision and recall at every distinct threshold, highest first."""
    score, truth = np.asarray(score, float), np.asarray(truth, int)
    order = np.argsort(-score, kind="stable")
    s, y = score[order], truth[order]
    tp, fp = np.cumsum(y == 1), np.cumsum(y == 0)
    last = np.append(s[1:] != s[:-1], True)        # tied scores cross together
    return s[last], tp[last] / y.sum(), tp[last] / (tp + fp)[last]


def cheapest_threshold(score, truth, c_fn, c_fp):
    """Threshold with the smallest total cost on validation data."""
    score, truth = np.asarray(score), np.asarray(truth)
    grid = np.unique(score)
    cost = [c_fn * np.sum((score < t) & (truth == 1)) + c_fp * np.sum((score >= t) & (truth == 0))
            for t in grid]
    return grid[int(np.argmin(cost))], min(cost)


def exact_interval(k, n, level=0.95):
    """Clopper-Pearson interval for a proportion, as binom.test() in R."""
    a = (1 - level) / 2
    lower = 0.0 if k == 0 else beta.ppf(a, k, n - k + 1)
    upper = 1.0 if k == n else beta.ppf(1 - a, k + 1, n - k)
    return lower, upper


def noise_study(screen_all, rng, n=80, p=2000, k=10):
    """Test accuracy on pure noise, with or without leakage in the screening."""
    X, y = rng.normal(size=(n, p)), np.tile([0, 1], n // 2)
    train = stratified_split(y, 0.5, rng)
    test = np.setdiff1d(np.arange(n), train)
    seen = np.arange(n) if screen_all else train
    Z, r = X[seen] - X[seen].mean(axis=0), y[seen] - y[seen].mean()
    cor = Z.T @ r / np.sqrt((Z**2).sum(axis=0) * (r**2).sum())
    best = np.argsort(-np.abs(cor))[:k]
    design = lambda rows: np.column_stack([np.ones(len(rows)), X[np.ix_(rows, best)]])
    coef, *_ = np.linalg.lstsq(design(train), y[train], rcond=None)
    return np.mean((design(test) @ coef > 0.5) == y[test])


if __name__ == "__main__":
    threshold, recall, precision = pr_curve([0.9, 0.8, 0.8, 0.3, 0.1], [1, 0, 1, 1, 0])
    print(recall.round(2))       # [0.33 0.67 1.   1.  ]
    print(precision.round(2))    # [1.   0.67 0.75 0.6 ]

    rng = np.random.default_rng(6028)
    y = np.repeat([0, 1], [3960, 40])
    print("never alarm:", class_metrics(y, np.zeros_like(y)))    # 99% accurate, recall 0

    # A calibrated score: x ~ N(0, 1) for healthy pumps, N(2, 1) for failing ones
    x = rng.normal(loc=2.0 * y)
    odds = 0.01 / 0.99 * np.exp(2 * x - 2)                        # Bayes' rule
    p = odds / (1 + odds)
    for t, r, q in zip(*pr_curve(p, y)):                          # fast curve vs definition
        m = class_metrics(y, p >= t)
        assert np.isclose(m["recall"], r) and np.isclose(m["precision"], q)

    t_hat, cost = cheapest_threshold(p, y, c_fn=5000, c_fp=100)
    print(f"threshold: theory {100 / 5100:.4f}, validation {t_hat:.4f}, cost {cost}")
    m = confusion(y, p >= t_hat)
    low, high = exact_interval(m[1, 1], m[1].sum())
    print(f"recall {m[1, 1]}/{m[1].sum()}, 95% interval {low:.2f} to {high:.2f}")
    assert np.allclose(exact_interval(38, 40), (0.8308, 0.9939), atol=1e-4)

    train = stratified_split(y, 0.8, rng)
    assert y[train].sum() == 32 and len(np.unique(train)) == len(train) == 3200

    leaky = np.mean([noise_study(True, rng) for _ in range(50)])
    honest = np.mean([noise_study(False, rng) for _ in range(50)])
    print(f"pure noise: screen first {leaky:.2f}, split first {honest:.2f}")
    assert leaky > 0.7 and abs(honest - 0.5) < 0.06
