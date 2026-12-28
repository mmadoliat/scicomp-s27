"""MSSC 6000, Lecture 16: floating-point computation (Python supplement).

The bits of a double, gaps between doubles, cancellation, compensated (Kahan)
summation and Welford's one-pass variance. Run with:  python 16-floating-point.py
"""
import math
import struct
import numpy as np


def float_bits(x):
    """Sign, exponent and fraction bits of a double, as strings."""
    b = f"{struct.unpack('>Q', struct.pack('>d', x))[0]:064b}"
    return b[0], b[1:12], b[12:]


def round_toy(x, p=3):
    """Round x > 0 to p significant bits (ties to even), as on the toy computer."""
    gap = 2.0 ** (math.floor(math.log2(x)) - p + 1)
    return round(x / gap) * gap


def sum_loop(x):
    """Ordinary left-to-right summation."""
    s = 0.0
    for v in x:
        s += v
    return s


def sum_kahan(x):
    """Compensated summation: carry the rounding error to the next term."""
    s, lost = 0.0, 0.0
    for v in x:
        y = v + lost
        t = s + y
        lost = y - (t - s)
        s = t
    return s


def var_textbook(x):
    """(sum of squares - n * mean^2) / (n - 1): squares the raw data."""
    n = len(x)
    return (np.sum(x**2) - n * np.mean(x) ** 2) / (n - 1)


def var_welford(x):
    """One pass, three numbers of memory, no squares of large numbers."""
    m = s = 0.0
    for k, v in enumerate(x, start=1):
        d = v - m
        m += d / k
        s += d * (v - m)
    return s / (k - 1)


def log_sum_exp(a):
    """log(sum(exp(a))) without overflow or underflow."""
    m = np.max(a)
    return m + np.log(np.sum(np.exp(a - m)))


if __name__ == "__main__":
    sign, exponent, fraction = float_bits(-6.25)
    print("bits of -6.25:", sign, exponent, fraction)
    assert int(exponent, 2) - 1023 == 2 and fraction.startswith("1001")

    print("gap at 1, 1e6, 1e16:", [math.ulp(v) for v in (1.0, 1e6, 1e16)])
    assert 1e16 + 1 == 1e16 and 0.1 + 0.2 != 0.3 and math.isclose(0.1 + 0.2, 0.3)

    s = 0.0
    for _ in range(15):                                   # stagnation on the toy computer
        s = round_toy(s + 0.625)
    print("toy computer, 15 times 0.625:", s, "exact:", 15 * 0.625)
    assert s == 8

    x = 1e16
    print("sqrt(x+1) - sqrt(x):", math.sqrt(x + 1) - math.sqrt(x),
          "rewritten:", 1 / (math.sqrt(x + 1) + math.sqrt(x)))

    x = [0.1] * 10**6
    exact = math.fsum(x)                                  # correctly rounded sum
    print("error of the loop:", sum_loop(x) - exact, " Kahan:", sum_kahan(x) - exact)
    assert sum_kahan(x) == exact

    z = np.arange(1, 1001) % 7                            # whole numbers: shifts are exact
    for offset in (0.0, 1e6, 1e9):
        shifted = z + offset
        print(f"offset {offset:8.0e}: textbook {var_textbook(shifted):12.6f}",
              f"Welford {var_welford(shifted):.6f}  numpy {np.var(shifted, ddof=1):.6f}")
        assert math.isclose(var_welford(shifted), np.var(z, ddof=1), rel_tol=1e-7)

    loglik = np.array([-1210.0, -1212.0, -1215.0])
    p = np.exp(loglik - log_sum_exp(loglik))
    print("posterior probabilities:", p.round(4))
    assert math.isclose(p.sum(), 1.0)
