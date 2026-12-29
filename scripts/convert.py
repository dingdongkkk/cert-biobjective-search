"""Convert between our graph format and the formats of the other solvers.

  python3 scripts/convert.py to-dimacs GRAPH.gr OUT.gr       "p sp n m", "a u v c1 c2", from 1
  python3 scripts/convert.py to-apex GRAPH.gr PREFIX         one DIMACS file per cost
  python3 scripts/convert.py to-xy GRAPH.gr OUT.xy           format of s-ahmadi/biobj
  python3 scripts/convert.py from-dimacs PREFIX < GRAPH      writes PREFIX.gr, and PREFIX.q with the
                                                             query from the first to the last vertex
"""

import sys


def read(path):
    with open(path) as f:
        n, _ = map(int, f.readline().split())
        return n, [tuple(map(int, line.split())) for line in f]


def main():
    command, args = sys.argv[1] if len(sys.argv) > 1 else "", sys.argv[2:]
    if command == "to-dimacs":
        n, arcs = read(args[0])
        with open(args[1], "w") as f:
            f.write(f"p sp {n} {len(arcs)}\n")
            f.writelines(f"a {u + 1} {v + 1} {a} {b}\n" for u, v, a, b in arcs)
    elif command == "to-apex":
        n, arcs = read(args[0])
        for k in (1, 2):
            with open(f"{args[1]}.c{k}.gr", "w") as f:
                f.write(f"p sp {n} {len(arcs)}\n")
                f.writelines(f"a {arc[0] + 1} {arc[1] + 1} {arc[k + 1]}\n" for arc in arcs)
    elif command == "to-xy":
        n, arcs = read(args[0])
        with open(args[1], "w") as f:
            f.write(f"nodes {n} edges {len(arcs)}\n")
            f.writelines(f"v {v} 0 0\n" for v in range(n))
            f.writelines(f"e {u} {v} {a} {b}\n" for u, v, a, b in arcs)
    elif command == "from-dimacs":
        arcs = []
        for line in sys.stdin:
            fields = line.split()
            if fields and fields[0] == "p":
                n = int(fields[2])
            elif fields and fields[0] == "a":
                u, v, a, b = map(int, fields[1:])
                arcs.append((u - 1, v - 1, a, b))
        with open(f"{args[0]}.gr", "w") as f:
            f.write(f"{n} {len(arcs)}\n")
            f.writelines(f"{u} {v} {a} {b}\n" for u, v, a, b in arcs)
        with open(f"{args[0]}.q", "w") as f:
            f.write(f"0 {n - 1}\n")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
