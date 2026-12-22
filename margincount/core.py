"""Exact counting of matrices with prescribed row/column margins.

Local weights come from a generating function F(z) = sum_t w_t z^t: a matrix
A contributes prod_ij w_{A_ij}.  Special cases: F = 1 (only the zero matrix),
F = 1 + z (binary matrices), F = 1/(1-z) (nonnegative integer contingency
tables), F = 1/(1-z)^2 (w_t = t+1), capped entries, signed weights, ...

Counting is exact (Fraction) dynamic programming over rows; the state is the
tuple of remaining column sums, kept sorted descending because the count is
invariant under permuting columns.  Brute-force enumerators are included as
independent oracles for small sizes.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import math


# ---------------------------------------------------------------- weights
def w_trivial(t):
    """F = 1: only entry 0 allowed."""
    return Fraction(1) if t == 0 else Fraction(0)


def w_binary(t):
    """F = 1 + z."""
    return Fraction(1) if t <= 1 else Fraction(0)


def w_contingency(t):
    """F = 1/(1-z): every nonnegative entry weight 1."""
    return Fraction(1)


def w_linear(t):
    """F = 1/(1-z)^2: w_t = t+1."""
    return Fraction(t + 1)


def w_geometric(c):
    """F = 1/(1-c z): w_t = c^t."""
    c = Fraction(c)
    return lambda t: c ** t


def w_cap(u):
    """Entries bounded by u, weight 1: F = 1 + z + ... + z^u."""
    return lambda t: Fraction(1) if t <= u else Fraction(0)


def w_signed(t):
    """F = 1/(1+z): w_t = (-1)^t (outside the paper's nonnegative class)."""
    return Fraction(1) if t % 2 == 0 else Fraction(-1)


def w_factorial(t):
    """F = e^z: w_t = 1/t! (not rational; included for contrast)."""
    return Fraction(1, math.factorial(t))


# ---------------------------------------------------------------- DP count
class MarginCounter:
    """Weighted count for fixed row margins, varying column margins."""

    def __init__(self, rows, weight):
        self.rows = tuple(sorted(rows, reverse=True))
        self.weight = weight
        self.states = 0
        self.transitions = 0

        rows_t = self.rows
        n = len(rows_t)
        w = weight

        @lru_cache(maxsize=None)
        def rec(i, rem):
            self.states += 1
            if i == n:
                return Fraction(1) if all(x == 0 for x in rem) else Fraction(0)
            r = rows_t[i]
            m = len(rem)
            suf = [0] * (m + 1)
            for j in range(m - 1, -1, -1):
                suf[j] = suf[j + 1] + rem[j]
            if r > suf[0]:
                return Fraction(0)
            total = Fraction(0)
            cur = [0] * m

            def dist(j, left, prod):
                nonlocal total
                if left > suf[j]:
                    return
                if j == m - 1:
                    t = left
                    if t <= rem[j]:
                        wt = w(t)
                        if wt:
                            cur[j] = t
                            self.transitions += 1
                            nr = tuple(sorted(
                                (rem[k] - cur[k] for k in range(m)),
                                reverse=True))
                            total += prod * wt * rec(i + 1, nr)
                    return
                hi = min(left, rem[j])
                for t in range(hi + 1):
                    wt = w(t)
                    if wt == 0:
                        continue
                    cur[j] = t
                    dist(j + 1, left - t, prod * wt)

            dist(0, r, Fraction(1))
            return total

        self._rec = rec

    def count(self, cols):
        if sum(self.rows) != sum(cols):
            return Fraction(0)
        return self._rec(0, tuple(sorted(cols, reverse=True)))


def count_matrices(rows, cols, weight):
    return MarginCounter(rows, weight).count(cols)


def count_unsorted_states(rows, cols, weight):
    """Same DP without sorting the remaining-column state (for comparison)."""
    rows = tuple(rows)
    n = len(rows)
    seen = set()

    @lru_cache(maxsize=None)
    def rec(i, rem):
        seen.add((i, rem))
        if i == n:
            return Fraction(1) if all(x == 0 for x in rem) else Fraction(0)
        r = rows[i]
        m = len(rem)
        total = Fraction(0)
        cur = [0] * m

        def dist(j, left, prod):
            nonlocal total
            if j == m - 1:
                t = left
                if t <= rem[j] and weight(t):
                    cur[j] = t
                    nr = tuple(rem[k] - cur[k] for k in range(m))
                    total += prod * weight(t) * rec(i + 1, nr)
                return
            for t in range(min(left, rem[j]) + 1):
                if weight(t) == 0:
                    continue
                cur[j] = t
                dist(j + 1, left - t, prod * weight(t))

        dist(0, r, Fraction(1))
        return total

    if sum(rows) != sum(cols):
        return Fraction(0), 0
    return rec(0, tuple(cols)), len(seen)


# ---------------------------------------------------------------- oracles
def brute_count(rows, cols, weight, cap=None):
    """Enumerate every matrix with entries <= cap (default: max margin)."""
    m, n = len(rows), len(cols)
    if cap is None:
        cap = max(max(rows, default=0), max(cols, default=0))
    total = Fraction(0)
    for flat in product(range(cap + 1), repeat=m * n):
        if any(sum(flat[i * n:(i + 1) * n]) != rows[i] for i in range(m)):
            continue
        if any(sum(flat[i * n + j] for i in range(m)) != cols[j]
               for j in range(n)):
            continue
        prod = Fraction(1)
        for t in flat:
            prod *= weight(t)
        total += prod
    return total


def gale_ryser(rows, cols):
    """Feasibility of a binary matrix with these margins (Gale-Ryser)."""
    if sum(rows) != sum(cols):
        return False
    if any(r < 0 or r > len(cols) for r in rows):
        return False
    if any(c < 0 or c > len(rows) for c in cols):
        return False
    r = sorted(rows, reverse=True)
    c = sorted(cols, reverse=True)
    # conjugate partition of r dominates c
    conj = [sum(1 for x in r if x > j) for j in range(len(cols))]
    return all(sum(c[:k]) <= sum(conj[:k]) for k in range(1, len(cols) + 1))


# ---------------------------------------------------------------- graphs
def count_graphs(degrees):
    """Labelled simple graphs with the given degree sequence (exact DP).

    Vertices are processed in order; when vertex i is reached, its remaining
    degree must be met by choosing neighbours among later vertices.
    """
    deg = tuple(degrees)
    n = len(deg)
    if sum(deg) % 2 or any(d < 0 or d >= n for d in deg):
        return 0

    @lru_cache(maxsize=None)
    def rec(i, rem):
        if i == n:
            return 1 if all(x == 0 for x in rem) else 0
        need = rem[i]
        later = [j for j in range(i + 1, n) if rem[j] > 0]
        if need > len(later):
            return 0
        total = 0
        for nbrs in combinations(later, need):
            nr = list(rem)
            nr[i] = 0
            for j in nbrs:
                nr[j] -= 1
            total += rec(i + 1, tuple(nr))
        return total

    return rec(0, deg)


def brute_graphs(degrees):
    n = len(degrees)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    total = 0
    for mask in range(1 << len(edges)):
        deg = [0] * n
        for k, (i, j) in enumerate(edges):
            if mask >> k & 1:
                deg[i] += 1
                deg[j] += 1
        if tuple(deg) == tuple(degrees):
            total += 1
    return total


def erdos_gallai(degrees):
    """Graphicality of a degree sequence (Erdos-Gallai)."""
    d = sorted(degrees, reverse=True)
    n = len(d)
    if sum(d) % 2 or any(x < 0 or x >= n for x in d):
        return False
    for k in range(1, n + 1):
        lhs = sum(d[:k])
        rhs = k * (k - 1) + sum(min(x, k) for x in d[k:])
        if lhs > rhs:
            return False
    return True


# ---------------------------------------------------------------- derived
def entry_distribution(rows, cols, weight):
    """Exact distribution of entry (0,0) under the weighted count.

    Returns dict t -> Fraction probability (weights may be signed, in which
    case these are signed masses summing to 1).
    """
    total = count_matrices(rows, cols, weight)
    if total == 0:
        return {}
    # Enumerate the rest of row 0 explicitly: fixing entry (0,0) does not
    # leave a rectangular margin problem, because row 0 and column 0 cross.
    rest_counter = MarginCounter(rows[1:], weight)
    dist = {}
    n = len(cols)
    for t in range(min(rows[0], cols[0]) + 1):
        wt = weight(t)
        if wt == 0:
            continue
        mass = Fraction(0)
        cur = [0] * (n - 1)

        def dist_row(j, left, prod):
            nonlocal mass
            if j == n - 1:
                if left == 0:
                    first = [t] + cur
                    rem = [cols[k] - first[k] for k in range(n)]
                    if all(x >= 0 for x in rem):
                        mass += prod * rest_counter.count(rem)
                return
            for x in range(min(left, cols[j + 1]) + 1):
                wx = weight(x)
                if wx == 0:
                    continue
                cur[j] = x
                dist_row(j + 1, left - x, prod * wx)

        dist_row(0, rows[0] - t, wt)
        mass /= total
        if mass:
            dist[t] = mass
    return dist


def finite_differences(values):
    """Successive difference rows of a sequence."""
    rows = [list(values)]
    while len(rows[-1]) > 1:
        prev = rows[-1]
        rows.append([prev[i + 1] - prev[i] for i in range(len(prev) - 1)])
    return rows
