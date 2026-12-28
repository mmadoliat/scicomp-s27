"""MSSC 6000, Lecture 3: reliable code (Python supplement).

Contracts, tolerances, bisection for the first bad version, a brute-force
oracle, mutation testing, and shrinking a failing input.
Run with:  python 03-reliable-code.py
"""
import inspect
import math
import numpy as np


def first_bad(is_bad, n):
    """Smallest v in 1..n with is_bad(v), assuming bad stays bad; n + 1 if none."""
    lo, hi = 0, n + 1                 # invariant: lo is good, hi is bad
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if is_bad(mid):
            hi = mid
        else:
            lo = mid
    return hi


def rmse(observed, predicted):
    """Root mean squared error of two numeric vectors of equal length >= 1."""
    observed, predicted = np.asarray(observed), np.asarray(predicted)
    for name, x in (("observed", observed), ("predicted", predicted)):
        if not np.issubdtype(x.dtype, np.number) or np.isnan(x).any():
            raise TypeError(f"`{name}` must be numeric without missing values")
    if observed.shape != predicted.shape:
        raise ValueError("`observed` and `predicted` must have the same length")
    if observed.size == 0:
        raise ValueError("need at least one observation")
    return math.sqrt(((observed - predicted) ** 2).mean())


def shrink(x, fails):
    """Drop elements one by one as long as the input still fails."""
    i = 0
    while i < len(x):
        shorter = x[:i] + x[i + 1:]
        if fails(shorter):
            x = shorter
        else:
            i += 1
    return x


# ---- the test suite: every test takes the function under test ----------------
def at(k):
    return lambda v: v >= k           # versions k, k + 1, ... are bad


def count_calls(f, n, k):
    calls = []
    f(lambda v: calls.append(v) or v >= k, n)
    return len(calls)


TESTS = {
    "known": lambda f: f(at(5), 8) == 5,
    "first": lambda f: f(at(1), 8) == 1,
    "last": lambda f: f(at(8), 8) == 8,
    "never": lambda f: f(at(math.inf), 8) == 9,
    "empty": lambda f: f(at(1), 0) == 1,
    "oracle": lambda f: all(f(at(k), n) == k for n in range(21) for k in range(1, n + 2)),
    "cost": lambda f: count_calls(f, 1000, 1000) <= 10,
}

MUTANTS = [("lo, hi = 0,", "lo, hi = 1,"), ("0, n + 1", "0, n"), ("> 1", "> 2"), ("> 1", "> 0"),
           ("if is_bad", "if not is_bad"), ("lo = mid", "lo = mid + 1"),
           ("hi = mid", "hi = mid - 1"), ("(lo + hi) // 2", "lo + 1")]


def mutate(old, new):
    """Plant one bug in the source text of first_bad and compile it again."""
    source = inspect.getsource(first_bad)
    assert old in source
    scope = {}
    exec(source.replace(old, new, 1), scope)
    return scope["first_bad"]


def passes(test, f, limit=5000):
    """An endless loop counts as a failure, because is_bad may be called `limit` times."""
    def guarded(is_bad, n):
        calls = 0

        def counted(v):
            nonlocal calls
            calls += 1
            if calls > limit:
                raise RuntimeError("endless loop")
            return is_bad(v)
        return f(counted, n)
    try:
        return bool(test(guarded))
    except RuntimeError:
        return False


if __name__ == "__main__":
    for n in range(21):                   # all situations with up to 20 versions
        for k in range(1, n + 2):
            assert first_bad(lambda v: v >= k, n) == k
    print("first_bad is right in all situations with up to 20 versions")

    assert 0.1 + 0.2 != 0.3 and math.isclose(0.1 + 0.2, 0.3)
    assert math.isclose(rmse([1, 2, 3], [1, 2, 5]), math.sqrt(4 / 3))
    for bad in ([2, 4], ["2", "4", "6"], [1.0, float("nan"), 2.0]):
        try:
            rmse([2, 4, 6], bad)
            raise AssertionError("this input should have been refused")
        except (TypeError, ValueError) as err:
            print("refused:", err)

    assert all(passes(test, first_bad) for test in TESTS.values())
    print("\nplanted change              caught by")
    for old, new in MUTANTS:
        mutant = mutate(old, new)
        caught = [name for name, test in TESTS.items() if not passes(test, mutant)]
        assert caught                     # no mutant survives the full suite
        print(f"{old:15s}-> {new:12s}", ", ".join(caught))

    def my_rank(x):
        return [int(r) + 1 for r in np.argsort(np.argsort(x, kind="stable"), kind="stable")]

    def true_rank(x):
        return [1 + sum(v < u for v in x) for u in x]

    rng = np.random.default_rng(6000)
    x = rng.integers(1, 41, size=30).tolist()
    small = shrink(x, lambda z: my_rank(z) != true_rank(z))
    print("\nshrunk from", len(x), "numbers to", small)
    assert len(small) == 2 and small[0] == small[1]
