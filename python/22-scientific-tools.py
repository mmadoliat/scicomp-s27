"""MSSC 6000, Lecture 22: reusable scientific tools (Python supplement).

A root finder with a contract, a common result class, a subclass that extends
its display, and three tests. Run with:  python 22-scientific-tools.py
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field


@dataclass
class SciCompResult:
    solution: object
    value: float
    method: str
    evals: int | None = None
    trace: list = field(default_factory=list)

    def __str__(self):
        return f"<{self.method}> value {self.value:.4g}, {self.evals} evaluations"


class RootResult(SciCompResult):
    def __str__(self):
        return f"Sign change near {self.solution:.6g}\n" + super().__str__()


def bisect(f, lower, upper, tol=1e-8, max_iter=200):
    """Find a point where the continuous function `f` changes sign.

    lower < upper, and f(lower) and f(upper) must have opposite signs. Returns a RootResult whose
    trace holds the interval width after every step.
    """
    if not lower < upper:
        raise ValueError(f"`lower` must be smaller than `upper`; got {lower} and {upper}.")
    f_lo, f_up = f(lower), f(upper)
    if f_lo * f_up > 0:
        raise ValueError(f"`f` must have opposite signs at `lower` and `upper`; "
                         f"got f({lower}) = {f_lo:.3g} and f({upper}) = {f_up:.3g}.")
    width = []
    for k in range(1, max_iter + 1):
        mid = (lower + upper) / 2
        if f(mid) * f_lo > 0:
            lower = mid
        else:
            upper = mid
        width.append(upper - lower)
        if width[-1] < tol:
            break
    return RootResult(mid, f(mid), "bisection", evals=k + 3, trace=width)


def pnorm(x, mean=0.0):
    return 0.5 * (1 + math.erf((x - mean) / math.sqrt(2)))


def test_known_answer():
    assert abs(bisect(math.cos, 0, 3).solution - math.pi / 2) < 1e-7


def test_invariant():
    width = bisect(math.cos, 0, 3).trace
    assert all(b < a for a, b in zip(width, width[1:]))


def test_error_message():
    try:
        bisect(math.cos, 0, 1)
    except ValueError as err:
        assert "opposite signs" in str(err)
    else:
        raise AssertionError("no error for an interval without a sign change")


if __name__ == "__main__":
    r = bisect(lambda x: 0.7 * pnorm(x) + 0.3 * pnorm(x, 4) - 0.9, -10, 10)
    print(r)                                       # RootResult.__str__, then super()
    print([c.__name__ for c in type(r).__mro__])   # the search order for methods
    for test in (test_known_answer, test_invariant, test_error_message):
        test()
    print("3 tests passed")
