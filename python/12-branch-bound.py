"""MSSC 6000, Lecture 12: branch and bound (Python supplement).

0/1 knapsack depth first (two bounds) and best first (heapq), an invalid bound
that loses the optimum, and the four-technicians assignment problem.
Run with:  python 12-branch-bound.py
"""
import heapq
from itertools import permutations, product
import numpy as np


def frac_bound(i, room, weight, value):
    """Best value of items i, i+1, ... if slices are allowed (items sorted by ratio)."""
    total = 0.0
    while i < len(weight) and weight[i] <= room:
        total, room, i = total + value[i], room - weight[i], i + 1
    if i < len(weight):
        total += value[i] * room / weight[i]
    return total


def sum_bound(i, room, weight, value):
    """Everything that is left might still fit: valid, but loose."""
    return sum(value[i:])


def greedy_fill(i, room, weight, value):
    """Greedy completion with whole items: NOT a valid upper bound."""
    total = 0
    for w, v in zip(weight[i:], value[i:]):
        if w <= room:
            total, room = total + v, room - w
    return total


def knapsack_bb(weight, value, capacity, bound=frac_bound):
    """Depth first. Items must be sorted by value / weight. Returns (bag, value, nodes)."""
    best, bag, nodes = 0, (), 0

    def visit(i, chosen, room, val):
        nonlocal best, bag, nodes
        nodes += 1
        if val > best:
            best, bag = val, chosen
        if i == len(weight) or val + bound(i, room, weight, value) <= best:
            return
        if weight[i] <= room:
            visit(i + 1, chosen + (i,), room - weight[i], val + value[i])
        visit(i + 1, chosen, room, val)

    visit(0, (), capacity, 0)
    return bag, best, nodes


def knapsack_best_first(weight, value, capacity):
    """Best bound first. Items must be sorted by value / weight."""
    def node(i, room, val):                             # smallest key = largest bound
        return (-val - frac_bound(i, room, weight, value), i, room, val)
    heap, best = [node(0, capacity, 0)], 0
    while heap and -heap[0][0] > best:                  # heap[0]: the best open node
        _, i, room, val = heapq.heappop(heap)
        best = max(best, val)
        for z in (1, 0):                                # take item i, or leave it
            if i < len(weight) and z * weight[i] <= room:
                heapq.heappush(heap, node(i + 1, room - z * weight[i], val + z * value[i]))
    return best


def assign_bb(cost, best=float("inf")):
    """Cheapest assignment; bound = cost so far + smallest free entry of each open row."""
    n, plan, nodes = len(cost), None, 0

    def visit(a, done):
        nonlocal best, plan, nodes
        nodes += 1
        free = [j for j in range(n) if j not in a]
        if done + sum(min(cost[i][j] for j in free) for i in range(len(a), n)) >= best:
            return
        if len(a) == n:
            best, plan = done, a
            return
        for j in free:
            visit(a + (j,), done + cost[len(a)][j])

    visit((), 0)
    return plan, best, nodes


def knapsack_brute(weight, value, capacity):
    return max(sum(v * z for v, z in zip(value, bag))
               for bag in product((0, 1), repeat=len(weight))
               if sum(w * z for w, z in zip(weight, bag)) <= capacity)


if __name__ == "__main__":
    w, v = [1, 3, 4, 5], [5, 14, 11, 8]
    print("balloon, depth first:", knapsack_bb(w, v, 7))            # ((1, 2), 25, 14)
    print("balloon, sum bound  :", knapsack_bb(w, v, 7, sum_bound))
    print("invalid bound       :", knapsack_bb([1, 4, 4, 6], [10, 10, 9, 13], 8, greedy_fill)[1],
          "instead of", knapsack_bb([1, 4, 4, 6], [10, 10, 9, 13], 8)[1])

    rng = np.random.default_rng(6000)
    wrong = 0
    for _ in range(200):
        w = rng.integers(1, 21, 8)
        v = rng.integers(1, 21, 8)
        order = np.argsort(-v / w, kind="stable")
        w, v, W = w[order].tolist(), v[order].tolist(), int(w.sum() // 2)
        best = knapsack_brute(w, v, W)
        assert knapsack_bb(w, v, W)[1] == knapsack_bb(w, v, W, sum_bound)[1] == best
        assert knapsack_best_first(w, v, W) == best
        wrong += knapsack_bb(w, v, W, greedy_fill)[1] < best
    print("wrong answers with the invalid bound:", wrong, "of 200")

    hours = [[6, 2, 5, 4], [5, 8, 7, 8], [3, 7, 2, 1], [6, 5, 7, 2]]
    print("technicians:", assign_bb(hours, best=15))                # ((1, 0, 2, 3), 11, 11)
    assert assign_bb(hours)[1] == min(sum(hours[i][p[i]] for i in range(4))
                                      for p in permutations(range(4)))
    print("all checks passed")
