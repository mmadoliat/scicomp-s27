"""MSSC 6000, Lecture 2: reproducible projects (Python supplement).

What must be re-run when an input changes (invalidation), in which order
(topological order), file fingerprints, and random streams.
Run with:  python 02-projects.py
"""
import hashlib
import platform
import sys
import numpy as np


def stale(changed, needs):
    """Everything that is out of date when the steps in `changed` change."""
    changed = set(changed)
    while True:
        hit = {step for step, deps in needs.items() if changed & set(deps)}
        if hit <= changed:
            return changed
        changed |= hit


def run_order(needs):
    """A valid order: every step comes after everything it needs."""
    done = []
    while len(done) < len(needs):
        ready = [s for s, deps in needs.items() if s not in done and set(deps) <= set(done)]
        if not ready:
            raise ValueError("circular dependency")
        done += ready
    return done


def fingerprint(text):
    """Short hash of a text: one changed digit gives another fingerprint."""
    return hashlib.md5(text.encode()).hexdigest()


def boot_mean(x, B, rng):
    """Percentile bootstrap interval; the generator is an argument, not global state."""
    means = [rng.choice(x, size=len(x)).mean() for _ in range(B)]
    return np.quantile(means, [0.025, 0.975])


if __name__ == "__main__":
    needs = {"raw": [], "style": [], "clean": ["raw"], "model": ["clean"],
             "fig1": ["clean", "style"], "fig2": ["model", "style"],
             "table": ["model"], "report": ["fig1", "fig2", "table"]}
    minutes = dict(raw=0, style=0, clean=2, model=60, fig1=1, fig2=1, table=1, report=3)
    print(sorted(stale(["style"], needs)))      # ['fig1', 'fig2', 'report', 'style']
    order = run_order(needs)
    print("run order:", order)
    assert all(order.index(d) < order.index(s) for s in needs for d in needs[s])
    for step in ["raw", "style", "model", "fig2"]:
        print(f"change {step:5s}: {sum(minutes[s] for s in stale([step], needs))} minutes")
    try:
        run_order({"a": ["b"], "b": ["c"], "c": ["a"]})
    except ValueError as err:
        print("a cycle is detected:", err)

    assert fingerprint("sensor 14: 85.0") != fingerprint("sensor 14: 20.0")

    x = np.array([12, 15, 9, 22, 17, 30, 11, 14])
    first = boot_mean(x, 500, np.random.default_rng(6000))
    second = boot_mean(x, 500, np.random.default_rng(6000))
    assert np.array_equal(first, second)        # same seed, same interval

    # one independent stream per task: the order of execution does not matter
    def run_tasks(ids):
        seeds = np.random.SeedSequence(6000).spawn(4)
        return {t: np.random.default_rng(seeds[t]).normal(size=100).mean() for t in ids}
    assert run_tasks([0, 1, 2, 3]) == run_tasks([3, 2, 1, 0])
    print("streams: laptop order and cluster order give the same results")

    print("receipt:", sys.version.split()[0], "| numpy", np.__version__, "|", platform.machine())
