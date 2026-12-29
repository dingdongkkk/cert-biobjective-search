"""Graphs from the proofs, on which certificates save exponentially many expansions.

  python3 scripts/make_family.py separation N PREFIX     seeds and certificates against either alone
  python3 scripts/make_family.py several N PREFIX        three certificates against one or two
  python3 scripts/make_family.py hierarchy N PREFIX R    R directions against any R-1

Writes PREFIX.gr and PREFIX.q (one query).
"""

import sys


def separation(n):
    """Front {(0, H), (H, 0)} and a chain of n diamonds between the two points."""
    H = 2 ** (n - 1) - 1
    s, t = 0, 1
    arcs = [(s, 2, 0, H), (2, t, 0, 0), (s, 3, H, 0), (3, t, 0, 0)]
    return add_chain(arcs, 4, n, s, t, entry=(1, 1), up=1, right=1)


def add_chain(arcs, first, n, s, t, entry, up, right):
    """Diamond i offers the choice between (right * 2^(i-1), 0) and (0, up * 2^(i-1))."""
    arcs.append((s, first, *entry))
    for i in range(1, n + 1):
        size = 2 ** (i - 1)
        a, b = first + n + i, first + 2 * n + i
        arcs += [(first + i - 1, a, right * size, 0), (a, first + i, 0, 0)]
        arcs += [(first + i - 1, b, 0, up * size), (b, first + i, 0, 0)]
    arcs.append((first + n, t, 0, 0))
    return first + 3 * n + 1, arcs


def several(n):
    """Front {(0, 4H), (H, H), (4H, 0)} and one chain in each of the two triangles."""
    H = 2 ** (n - 1) - 1
    s, t = 0, 1
    arcs = [(s, 2, 0, 4 * H), (2, t, 0, 0), (s, 3, H, H), (3, t, 0, 0), (s, 4, 4 * H, 0), (4, t, 0, 0)]
    size, arcs = add_chain(arcs, 5, n, s, t, entry=(1, H + 1), up=3, right=1)
    return add_chain(arcs, size, n, s, t, entry=(H + 1, 1), up=1, right=3)


def hierarchy(n, r):
    """Front {(0, H), (H, 0)} and r chains; chain j is closed only by the direction (1, j)."""
    M = 2**n
    H = (r + 1) * M
    s, t = 0, 1
    arcs = [(s, t, 0, H), (s, t, H, 0)]
    steps = [2**i for i in range(n)] + [M + 1]
    size = 2
    for j in range(1, r + 1):
        arcs.append((s, size, H - j * M, H - M))
        for step in steps:
            arcs += [(size, size + 1, j * step, 0), (size, size + 1, 0, step)]
            size += 1
        arcs.append((size, t, 0, 0))
        size += 1
    return size, arcs


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    kind, n, prefix = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    if kind == "hierarchy":
        size, arcs = hierarchy(n, int(sys.argv[4]))
    else:
        size, arcs = {"separation": separation, "several": several}[kind](n)
    with open(f"{prefix}.gr", "w") as f:
        f.write(f"{size} {len(arcs)}\n")
        f.writelines("{} {} {} {}\n".format(*arc) for arc in arcs)
    with open(f"{prefix}.q", "w") as f:
        f.write("0 1\n")


if __name__ == "__main__":
    main()
