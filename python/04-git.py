"""MSSC 6000, Lecture 4: a tiny model of Git (Python supplement).

Commits are snapshots with parents, branches are labels, a merge compares two
snapshots with their merge base, and bisection finds the first bad commit.
Run with:  python 04-git.py
"""
import hashlib


def ancestors(commit, parents):
    """The commit itself and everything reachable through its parents."""
    seen, todo = set(), [commit]
    while todo:
        c = todo.pop()
        if c not in seen:
            seen.add(c)
            todo.extend(parents[c])
    return seen


def merge_base(a, b, parents):
    """Newest common ancestors: common ancestors that no other one can reach."""
    common = ancestors(a, parents) & ancestors(b, parents)
    return sorted(c for c in common
                  if not any(c in ancestors(d, parents) for d in common - {c}))


def merge_lines(base, ours, theirs):
    """Three-way merge of three files with the same number of lines."""
    merged, conflicts = [], []
    for i, (b, o, t) in enumerate(zip(base, ours, theirs), start=1):
        if o == t or t == b:          # same change, or only we changed it
            merged.append(o)
        elif o == b:                  # only they changed it
            merged.append(t)
        else:                         # two different wishes
            conflicts.append(i)
            merged += ["<<<<<<< ours", o, "=======", t, ">>>>>>> theirs"]
    return merged, conflicts


class Repo:
    """Snapshots, labels and HEAD. A commit name is a hash of its content and parents."""

    def __init__(self):
        self.parents, self.files, self.message = {}, {}, {}
        self.branches, self.head = {"main": None}, "main"

    def commit(self, files, message, other_parent=None):
        here = self.branches[self.head]
        parents = [p for p in (here, other_parent) if p is not None]
        name = hashlib.sha1(repr((sorted(files.items()), parents, message)).encode()).hexdigest()[:7]
        self.parents[name], self.files[name], self.message[name] = parents, dict(files), message
        self.branches[self.head] = name            # only the current label moves
        return name

    def branch(self, label):
        self.branches[label] = self.branches[self.head]

    def switch(self, label):
        self.head = label
        return dict(self.files[self.branches[label]])


if __name__ == "__main__":
    parents = {"A": [], "B": ["A"], "C": ["B"], "D": ["C"], "E": ["D"], "F": ["C"], "M": ["F", "E"]}
    common = ancestors("F", parents) & ancestors("E", parents)            # A, B, C
    base = [c for c in common if not any(c in ancestors(d, parents) for d in common - {c})]
    print(base)                                                           # ['C']
    assert merge_base("F", "E", parents) == base == ["C"]

    # the same history as in the lecture, with real snapshots
    repo = Repo()
    a = repo.commit({"spread.R": "max(x) - min(x)"}, "Add spread()")
    repo.branch("robust")
    assert repo.branches["robust"] == repo.branches["main"] == a          # a label, not a copy
    repo.switch("robust")
    d = repo.commit({"spread.R": "diff(range(x, na.rm = TRUE))"}, "Ignore missing values")
    files = repo.switch("main")
    assert files["spread.R"] == "max(x) - min(x)"                         # the old snapshot is back
    f = repo.commit({**files, "README": "Spring 2027"}, "Add a README")
    m = repo.commit({"spread.R": "diff(range(x, na.rm = TRUE))", "README": "Spring 2027"},
                    "Merge robust", other_parent=d)
    assert repo.parents[m] == [f, d] and merge_base(f, d, repo.parents) == [a]
    print("main:", [repo.message[c] for c in (m, f, d, a)])

    # the group activity
    base = ["report <- function(x, digits = 2) {", "  x <- x[!is.na(x)]", "  center <- mean(x)",
            "  n <- length(x)", "  spread <- sd(x)", "  out <- c(n, center, spread)",
            "  round(out, digits)", "}"]
    ana, ben = list(base), list(base)
    ana[0], ana[2], ana[6] = ("report <- function(x, places = 2) {", "  center <- median(x)",
                              "  round(out, places)")
    ben[2], ben[4] = "  center <- mean(x, trim = 0.1)", "  spread <- mad(x)"
    merged, conflicts = merge_lines(base, ana, ben)
    print("\n".join(merged))
    assert conflicts == [3]

    # the merge rule is symmetric except for the order inside a conflict
    other, same = merge_lines(base, ben, ana)
    assert same == conflicts and len(other) == len(merged)
