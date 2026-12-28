"""MSSC 6000, Lecture 5: complexity and empirical scaling (Python supplement).

Three ways to check a list for duplicates (all pairs, sorting, hashing), exact
operation counts, and the doubling experiment with its log-log slope.
Run with:  python 05-complexity.py
"""
import time
import numpy as np


def has_dup_pairs(x):
    """Compare all pairs: n(n-1)/2 comparisons in the worst case."""
    n = len(x)
    for i in range(n - 1):
        for j in range(i + 1, n):
            if x[i] == x[j]:
                return True
    return False


def has_dup_sort(x):
    """O(n log n): equal values are neighbors after sorting."""
    s = sorted(x)
    return any(a == b for a, b in zip(s, s[1:]))


def has_dup_set(x):
    """Expected O(n): a Python set is a hash table."""
    seen = set()
    for v in x:
        if v in seen:
            return True
        seen.add(v)
    return False


def time_scaling(f, sizes, make_input, reps=3):
    """Smallest of `reps` run times of f(make_input(n)) for every n in sizes."""
    seconds = []
    for n in sizes:
        x = make_input(n)                       # built outside the clock
        runs = []
        for _ in range(reps):
            start = time.process_time()         # CPU time: other programs matter less
            f(x)
            runs.append(time.process_time() - start)
        seconds.append(min(runs))
    return np.array(seconds)


def scaling_exponent(n, seconds):
    """Slope of the least-squares line of log(seconds) on log(n)."""
    return np.polyfit(np.log(n), np.log(seconds), 1)[0]


def count_comparisons(n):
    """Exact number of comparisons of has_dup_pairs without duplicates."""
    return sum(n - i for i in range(1, n + 1))


if __name__ == "__main__":
    print(has_dup_set([17, 45, 62, 8]), has_dup_set([17, 45, 17]))        # False True

    rng = np.random.default_rng(6000)
    for _ in range(500):                                                  # correct first
        x = rng.integers(0, 200, size=rng.integers(2, 21)).tolist()
        truth = len(np.unique(x)) < len(x)
        assert has_dup_pairs(x) == has_dup_sort(x) == has_dup_set(x) == truth
    print("the three methods agree with numpy on 500 random inputs")

    assert all(count_comparisons(n) == n * (n - 1) // 2 for n in range(1, 200))
    print("comparisons, n = 10 and 20:", count_comparisons(10), count_comparisons(20))

    n = np.array([200, 400, 800, 1600])
    assert abs(scaling_exponent(n, 3e-6 * n**2.0) - 2) < 1e-9             # known answer

    def distinct(size):
        return rng.permutation(size).tolist()

    slope = scaling_exponent(n, time_scaling(has_dup_pairs, n, distinct, reps=5))
    print(f"pairs: slope {slope:.2f}  (theory 2)")
    big = n * 100
    for f in (has_dup_sort, has_dup_set):
        slope = scaling_exponent(big, time_scaling(f, big, distinct, reps=5))
        print(f"{f.__name__}: slope {slope:.2f}  (theory about 1)")
