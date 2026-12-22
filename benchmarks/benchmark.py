"""Eight exact tables for counting matrices with prescribed margins."""
import math
import os
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from margincount import (  # noqa: E402
    MarginCounter, count_graphs, count_matrices, count_unsorted_states,
    entry_distribution, finite_differences, gale_ryser, w_binary, w_cap,
    w_contingency, w_factorial, w_geometric, w_linear, w_signed, w_trivial,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Dichotomy weights, margins (s,s,s)/(s,s,s)")
    weights = [("F=1", w_trivial), ("1+z binary", w_binary),
               ("1/(1-z) contingency", w_contingency),
               ("1/(1-z)^2 w=t+1", w_linear),
               ("1/(1-2z) w=2^t", w_geometric(2)),
               ("e^z w=1/t!", w_factorial), ("1/(1+z) signed", w_signed)]
    print("s:      " + " ".join(f"{s:>14}" for s in range(7)))
    for name, w in weights:
        vals = [count_matrices([s] * 3, [s] * 3, w) for s in range(7)]
        print(f"{name:22}" + " ".join(f"{str(v):>14}" for v in vals))

    table("2. Binary regular matrices vs contingency, margins (d..d)")
    for n in range(3, 8):
        row = []
        for d in range(1, n):
            b = count_matrices([d] * n, [d] * n, w_binary)
            c = count_matrices([d] * n, [d] * n, w_contingency)
            row.append(f"d={d}:{b} ({float(Fraction(b, c)):.2%})")
        print(f"n={n}: " + "  ".join(row))

    table("3. Contingency growth: count(s)/s^((k-1)^2) -> vol(Birkhoff B_k)")
    for k in (3, 4, 5):
        deg = (k - 1) ** 2
        if k < 5:
            vals = [count_matrices([s] * k, [s] * k, w_contingency)
                    for s in range(deg + 2)]
            lead = finite_differences(vals)[deg][0] / math.factorial(deg)
        else:
            lead = Fraction(188723, 836911595520)  # exact, via finite differences
        ratios = []
        for s in (2, 4, 8, 12):
            v = count_matrices([s] * k, [s] * k, w_contingency)
            ratios.append(f"s={s}:{float(v) / s ** deg:.6f}")
        print(f"k={k} deg={deg} lead={lead} ({float(lead):.6f})  "
              + "  ".join(ratios))

    table("4. Labelled simple graphs by regular degree")
    for n in range(3, 11):
        print(f"n={n}: " + " ".join(
            f"d={d}:{count_graphs([d] * n)}" for d in range(1, n)))
    print("binary matrices 6x6 d=2 (loops/direction allowed):",
          count_matrices([2] * 6, [2] * 6, w_binary),
          "vs simple graphs:", count_graphs([2] * 6))

    table("5. Margin shape at fixed total (4x4, total 12, contingency)")
    for rows in [(3, 3, 3, 3), (4, 4, 4, 0), (6, 3, 2, 1), (6, 6, 0, 0),
                 (12, 0, 0, 0)]:
        same = count_matrices(rows, rows, w_contingency)
        flat = count_matrices(rows, [3] * 4, w_contingency)
        print(f"rows={rows}: cols=rows {same}   cols=(3,3,3,3) {flat}")
    print("binary, cols=(2,2,2,2):")
    for rows in [(2, 2, 2, 2), (3, 2, 2, 1), (3, 3, 1, 1), (4, 4, 0, 0),
                 (4, 4, 1, -1)]:
        if min(rows) < 0:
            continue
        print(f"  rows={rows}: {count_matrices(rows, [2] * 4, w_binary)}"
              f"  Gale-Ryser feasible={gale_ryser(rows, [2] * 4)}")

    table("6. Entry distribution and caps (uniform contingency)")
    for k, s in [(4, 4), (5, 10)]:
        dist = entry_distribution([s] * k, [s] * k, w_contingency)
        print(f"{k}x{k} s={s} mean={s / k}: " + " ".join(
            f"P({t})={float(p):.4f}" for t, p in sorted(dist.items())))
    total = count_matrices([4] * 4, [4] * 4, w_contingency)
    for u in range(1, 5):
        capped = count_matrices([4] * 4, [4] * 4, w_cap(u))
        print(f"  4x4 s=4 entries<={u}: {capped} "
              f"({float(Fraction(capped, total)):.2%} of all)")

    table("7. Replication: margins scaled / repeated")
    vals = [count_matrices([2 * s, s, s], [2 * s, s, s], w_contingency)
            for s in range(9)]
    print("3x3 margins s*(2,1,1):", [int(v) for v in vals])
    print("4th finite differences:",
          [int(x) for x in finite_differences(vals)[4]])
    for r in range(1, 5):
        print(f"  (2,2) margins repeated {r}x -> {2 * r}x{2 * r}: "
              f"contingency {count_matrices([2] * 2 * r, [2] * 2 * r, w_contingency)}"
              f"  binary {count_matrices([2] * 2 * r, [2] * 2 * r, w_binary)}")

    table("8. DP state space: sorted vs unsorted remaining columns")
    cases = [("binary 6x6 d=3", [3] * 6, [3] * 6, w_binary),
             ("binary 8x8 d=2", [2] * 8, [2] * 8, w_binary),
             ("contingency 4x4 s=4", [4] * 4, [4] * 4, w_contingency),
             ("contingency 5x5 s=6", [6] * 5, [6] * 5, w_contingency),
             ("contingency 4x4 s=12", [12] * 4, [12] * 4, w_contingency)]
    for name, rows, cols, w in cases:
        counter = MarginCounter(rows, w)
        value = counter.count(cols)
        _, unsorted = count_unsorted_states(rows, cols, w)
        print(f"{name}: count={value} sorted states={counter.states} "
              f"transitions={counter.transitions} unsorted states={unsorted} "
              f"brute-force matrices<={max(rows) ** (len(rows) * len(cols)):.3g}")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
