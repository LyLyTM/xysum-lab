"""Toy simulation of support-sensitive X+Y sorting (arXiv:2612.28799).

Given two nondecreasing arrays X, Y of length n, list all n^2 index pairs
in order of X[i] + Y[j] (ties lexicographic) using only comparisons of
pair sums.  Let S be the number of distinct sums.  The paper gives

* a deterministic balanced row-merge in O(N [1 + log2(1 + S/n)]) time,
  hence Theta(N) when S = O(n), robust to O(n/log n) unknown outliers;
* a Las Vegas forest + finite-field kernel fingerprint algorithm in
  O(N + S log n) expected time: sort the cells in randomly marked rows
  and columns, keep a forest of at most 2n equalities, draw one further
  batch of O(n) equal-sum pairs, group cells by kernel fingerprints of
  the equality matrix, verify each group, and sort only one
  representative per group (S + O(n^{7/4}) representatives in
  expectation).

This module re-implements both algorithms faithfully at toy scale with
exact comparison / record / representative counting, plus heap merge and
full-sort baselines and an exact oracle (enumerate all sums).
"""

from __future__ import annotations

import heapq
import math
import random
from collections import Counter, defaultdict

# ---------------------------------------------------------------- families


def fam_ap(n):
    """X = Y = 0..n-1: S = 2n-1, the smallest possible support."""
    return list(range(n)), list(range(n))


def fam_distinct(n):
    """X[i]=i, Y[j]=n*j: all n^2 sums distinct, S = N."""
    return list(range(n)), [n * j for j in range(n)]


def fam_original(n):
    """Example 1 of the paper: X[i]=i, Y[j]=g*j with g=sqrt(n)."""
    g = max(1, round(math.isqrt(n)))
    return list(range(n)), [g * j for j in range(n)]


def fam_symmetric(m):
    """Example 1 symmetric construction, n = 2m, S = Theta(n^{3/2}).

    X = Y = {0..m-1} union {tau + g*j}, g = sqrt(m), tau = 4 m^2.
    Balanced merging is Omega(N log n) in either orientation.
    """
    g = max(1, round(math.isqrt(m)))
    tau = 4 * m * m
    vals = list(range(m)) + [tau + g * j for j in range(m)]
    return vals, list(vals)


def fam_scales(n):
    """Two-scale family (own variant of the paper's 'scales' input):
    X has coarse blocks, Y finer blocks, so S = Theta(n^{3/2})."""
    bx = max(2, round(math.sqrt(n)))
    by = max(2, bx // 2)
    X = [(i // bx) * (16 * n) + (i % bx) for i in range(n)]
    Y = [(j // by) * (n // 4) + (j % by) for j in range(n)]
    return X, Y


def fam_blocks(n, blocks=4):
    """A few dense AP blocks far apart on both axes."""
    per = max(1, n // blocks)
    vals = []
    for b in range(blocks):
        vals.extend(b * 100 * per + t for t in range(per))
    vals = vals[:n]
    while len(vals) < n:
        vals.append(vals[-1] + 1)
    return vals, list(vals)


def fam_random_range(n, span, rng):
    """Sorted uniform integers in [0, span): S interpolates with span."""
    return (sorted(rng.randrange(span) for _ in range(n)),
            sorted(rng.randrange(span) for _ in range(n)))


def fam_outliers(n, k, rng):
    """AP base (S0 = 2n-1) with k unknown outliers per array."""
    X = list(range(n))
    Y = list(range(n))
    for arr in (X, Y):
        for _ in range(k):
            arr[rng.randrange(n)] = rng.randrange(10 * n, 10 * n + n * n)
        arr.sort()
    return X, Y


def fam_duplicates(n, distinct, rng):
    """Only `distinct` distinct values per axis, heavily repeated."""
    base_x = sorted(rng.randrange(10 * distinct) for _ in range(distinct))
    base_y = sorted(rng.randrange(10 * distinct) for _ in range(distinct))
    X = sorted(rng.choice(base_x) for _ in range(n))
    Y = sorted(rng.choice(base_y) for _ in range(n))
    return X, Y


# ------------------------------------------------------------------- oracle


def oracle(X, Y):
    """Exact support statistics by enumerating all pair sums."""
    mult = Counter()
    rows_of = defaultdict(set)
    for i, x in enumerate(X):
        for j, y in enumerate(Y):
            s = x + y
            mult[s] += 1
            rows_of[s].add(i)
    n = len(X)
    N = n * len(Y)
    S = len(mult)
    return {
        "n": n,
        "N": N,
        "S": S,
        "redundant": N - S,
        "equalities": sum(m * (m - 1) // 2 for m in mult.values()),
        "max_mult": max(mult.values()) if mult else 0,
        "mult": mult,
        "r_v": {s: len(r) for s, r in rows_of.items()},
    }


def sorted_pairs(X, Y):
    return sorted(((X[i] + Y[j], i, j) for i in range(len(X))
                   for j in range(len(Y))))


# ------------------------------------------------------- counting primitives


def mergesort_count(items, key=lambda z: z):
    """Stable mergesort returning (sorted list, comparison count)."""
    items = list(items)
    if len(items) <= 1:
        return items, 0
    mid = len(items) // 2
    left, cl = mergesort_count(items[:mid], key)
    right, cr = mergesort_count(items[mid:], key)
    out, comps, a, b = [], cl + cr, 0, 0
    while a < len(left) and b < len(right):
        comps += 1
        if key(right[b]) < key(left[a]):
            out.append(right[b])
            b += 1
        else:
            out.append(left[a])
            a += 1
    out.extend(left[a:])
    out.extend(right[b:])
    return out, comps


class _Counted:
    __slots__ = ("key", "counter")

    def __init__(self, key, counter):
        self.key = key
        self.counter = counter

    def __lt__(self, other):
        self.counter[0] += 1
        return self.key < other.key


def heap_merge(X, Y):
    """Classic k-way heap merge of the n sorted rows."""
    counter = [0]
    heap = []
    for i, x in enumerate(X):
        heapq.heappush(heap, _Counted((x + Y[0], i, 0), counter))
    out = []
    while heap:
        top = heapq.heappop(heap).key
        s, i, j = top
        out.append(top)
        if j + 1 < len(Y):
            heapq.heappush(heap, _Counted((X[i] + Y[j + 1], i, j + 1),
                                           counter))
    return {"order": out, "comparisons": counter[0]}


def balanced_merge(X, Y):
    """Algorithm 1 of the paper: balanced merging of adjacent row blocks.

    Records are (sum, [cells]) with tied cells concatenated on merge.
    Counts merge steps, Less-checks (equality costs two directed checks,
    as in the paper's model) and records read per level.
    """
    blocks = []
    for i, x in enumerate(X):
        records = []
        for j, y in enumerate(Y):
            s = x + y
            if records and records[-1][0] == s:
                records[-1][1].append((i, j))
            else:
                records.append([s, [(i, j)]])
        blocks.append(records)
    steps = less_checks = records_read = 0
    per_level = []
    while len(blocks) > 1:
        nxt = []
        level_read = 0
        for t in range(0, len(blocks) - 1, 2):
            left, right = blocks[t], blocks[t + 1]
            level_read += len(left) + len(right)
            merged, a, b = [], 0, 0
            while a < len(left) and b < len(right):
                steps += 1
                sa, sb = left[a][0], right[b][0]
                if sa < sb:
                    less_checks += 1
                    merged.append(left[a])
                    a += 1
                elif sb < sa:
                    less_checks += 2
                    merged.append(right[b])
                    b += 1
                else:
                    less_checks += 2
                    left[a][1].extend(right[b][1])
                    merged.append(left[a])
                    a += 1
                    b += 1
            merged.extend(left[a:])
            merged.extend(right[b:])
            nxt.append(merged)
        if len(blocks) % 2:
            nxt.append(blocks[-1])
        per_level.append(level_read)
        records_read += level_read
        blocks = nxt
    order = []
    for s, cells in blocks[0]:
        order.extend((s, i, j) for (i, j) in cells)
    return {"order": order, "steps": steps, "less_checks": less_checks,
            "records_read": records_read, "per_level": per_level,
            "root_records": len(blocks[0])}


def theorem1_bounds(X, Y):
    """The two bounds of Theorem 1, evaluated exactly."""
    oc = oracle(X, Y)
    n, N, S = oc["n"], oc["N"], oc["S"]
    bound_rv = N + sum(r * math.log2(n / r) for r in oc["r_v"].values())
    bound_s = N * (1 + math.log2(1 + S / n))
    return {"bound_rv": bound_rv, "bound_s": bound_s, "S": S, "N": N}


# ------------------------------------------------------------- linear algebra


def _row_diff(z, w, a):
    """v_z - v_w as a sparse dict over d = a + b label columns."""
    row = {}
    for col, coef in ((z[0], 1), (a + z[1], 1), (w[0], -1), (a + w[1], -1)):
        row[col] = row.get(col, 0) + coef
        if row[col] == 0:
            del row[col]
    return row


def _canonical(row):
    if not row:
        return ()
    items = sorted(row.items())
    if items[0][1] < 0:
        items = [(c, -v) for c, v in items]
    return tuple(items)


def nullspace_basis(rows, d, p):
    """Basis of {f in F_p^d : A f = 0} by sparse Markowitz elimination.

    Rows are sparse dicts col -> coef (small integers).  Returns a list of
    dense vectors (lists of length d) over F_p.
    """
    mat = []
    for row in rows:
        r = {c: v % p for c, v in row.items() if v % p}
        if r:
            mat.append(r)
    pivot_col_of_row = []
    used_cols = set()
    # Forward elimination to row echelon form with Markowitz pivoting.
    active = list(range(len(mat)))
    pivots = []  # (row_dict, pivot_col)
    while active:
        col_count = Counter()
        for ri in active:
            for c in mat[ri]:
                col_count[c] += 1
        best = None
        for ri in active:
            r = mat[ri]
            for c in r:
                if c in used_cols:
                    continue
                cost = (len(r) - 1) * (col_count[c] - 1)
                if best is None or cost < best[0]:
                    best = (cost, ri, c)
        if best is None:
            break
        _, pri, pcol = best
        prow = mat[pri]
        inv = pow(prow[pcol], -1, p)
        prow = {c: v * inv % p for c, v in prow.items()}
        mat[pri] = prow
        used_cols.add(pcol)
        pivots.append((prow, pcol))
        rest = []
        for ri in active:
            if ri == pri:
                continue
            r = mat[ri]
            if pcol in r:
                factor = r[pcol]
                for c, v in prow.items():
                    nv = (r.get(c, 0) - factor * v) % p
                    if nv:
                        r[c] = nv
                    elif c in r:
                        del r[c]
            if r:
                rest.append(ri)
        active = rest
    pivot_cols = [c for _, c in pivots]
    free_cols = [c for c in range(d) if c not in used_cols]
    # Back-substitution: express each pivot variable in terms of free ones.
    # pivots are in elimination order; later pivot rows may contain earlier
    # pivot columns only if Markowitz chose them -- it cannot, since used
    # columns are excluded as pivots but may still appear in later rows.
    # Solve by processing pivots in reverse and substituting.
    expr = {}  # pivot col -> dict free col -> coef, f_pivot = sum coef*f_free
    for prow, pcol in reversed(pivots):
        acc = {}
        for c, v in prow.items():
            if c == pcol:
                continue
            if c in expr:
                for fc, fv in expr[c].items():
                    acc[fc] = (acc.get(fc, 0) - v * fv) % p
            elif c not in used_cols:
                acc[c] = (acc.get(c, 0) - v) % p
            # c a later pivot already substituted via expr; c an earlier
            # pivot not yet in expr cannot occur in this row because the
            # earlier pivot step eliminated it from all then-active rows.
        expr[pcol] = {c: v for c, v in acc.items() if v}
    basis = []
    for fc in free_cols:
        vec = [0] * d
        vec[fc] = 1
        for pcol in pivot_cols:
            vec[pcol] = expr[pcol].get(fc, 0)
        basis.append(vec)
    return basis


def _primes_in(lo, hi):
    sieve = [True] * hi
    sieve[0] = sieve[1] = False
    for q in range(2, int(hi ** 0.5) + 1):
        if sieve[q]:
            for t in range(q * q, hi, q):
                sieve[t] = False
    return [q for q in range(max(lo, 2), hi) if sieve[q]]


def staircase_class(U, V, target):
    """All cells (i, j) with U[i] + V[j] == target, staircase scan.

    Returns (cells, visits).  Faithful to Section 4.3 of the paper.
    """
    cells = []
    visits = 0
    i, j = 0, len(V) - 1
    while i < len(U) and j >= 0:
        visits += 1
        s = U[i] + V[j]
        if s < target:
            i += 1
        elif s > target:
            j -= 1
        else:
            cells.append((i, j))
            i += 1
            j -= 1
    cells.sort()
    return cells, visits


class _DSU:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx != ry:
            self.parent[rx] = ry
            return True
        return False


# ------------------------------------------------------- forest + fingerprint


def forest_kernel(X, Y, rng, mark_prob=None, draws_mult=1.0,
                  use_forest=True, use_draws=True, max_dims=8,
                  forced_prime=None, exact_partition=True, ablations=True):
    """Algorithm 2 of the paper (toy-faithful), with ablations.

    Returns representative counts for the full method and for
    draws-only / forest-only / direct-merging variants computed from the
    same sample, plus comparison accounting.
    """
    n = len(X)
    U = sorted(set(X))
    V = sorted(set(Y))
    a, b = len(U), len(V)
    d = a + b
    P = a * b
    if mark_prob is None:
        T = 2 ** math.ceil(math.log2(max(n, 2)) / 4)
        mark_prob = 1.0 / T
    else:
        T = round(1.0 / mark_prob) if mark_prob > 0 else None
    marked = [rng.random() < mark_prob for _ in range(d)]

    # Listed cells: at least one marked endpoint (row-major).
    listed = [(i, j) for i in range(a) for j in range(b)
              if marked[i] or marked[a + j]]
    listed_sorted, partial_comps = mergesort_count(
        listed, key=lambda z: U[z[0]] + V[z[1]])

    # Forest of equalities from equal-sum runs of the listed cells.
    star = d
    dsu = _DSU(d + 1)
    forest_rows = []
    direct_pairs = []

    def g(z):
        if not marked[z[0]]:
            return z[0]
        if not marked[a + z[1]]:
            return a + z[1]
        return star

    run_start = 0
    for t in range(1, len(listed_sorted) + 1):
        if (t == len(listed_sorted)
                or U[listed_sorted[t][0]] + V[listed_sorted[t][1]]
                != U[listed_sorted[run_start][0]]
                + V[listed_sorted[run_start][1]]):
            w = listed_sorted[run_start]
            for z in listed_sorted[run_start + 1:t]:
                direct_pairs.append((w, z))
                if dsu.union(g(w), g(z)):
                    forest_rows.append(_row_diff(w, z, a))
            run_start = t

    # One batch of equal-sum draws (Section 4.3).
    n_draws = int(round(draws_mult * d)) if use_draws else 0
    draw_rows = []
    draw_pairs = []
    self_draws = dup_rows = stair_visits = 0
    seen_rows = set()
    for _ in range(n_draws):
        z = (rng.randrange(a), rng.randrange(b))
        cls, visits = staircase_class(U, V, U[z[0]] + V[z[1]])
        stair_visits += visits
        w = cls[rng.randrange(len(cls))]
        if w == z:
            self_draws += 1
            continue
        draw_pairs.append((z, w))
        row = _row_diff(z, w, a)
        key = _canonical(row)
        if key in seen_rows:
            dup_rows += 1
            continue
        seen_rows.add(key)
        draw_rows.append(row)

    cells = [(i, j) for i in range(a) for j in range(b)]
    sums = {z: U[z[0]] + V[z[1]] for z in cells}

    def partition_R(rows, p=2_147_483_647):
        """Exact kernel partition: R = #groups of equal fingerprint."""
        basis = nullspace_basis(rows, d, p)
        groups = {}
        for z in cells:
            fp = tuple((vec[z[0]] + vec[a + z[1]]) % p for vec in basis)
            groups.setdefault(fp, z)
        return len(groups), len(basis)

    def direct_R(pairs):
        dsu_cells = _DSU(P)
        for z, w in pairs:
            dsu_cells.union(z[0] * b + z[1], w[0] * b + w[1])
        return len({dsu_cells.find(t) for t in range(P)})

    rows_all = (forest_rows if use_forest else []) + draw_rows
    result = {
        "a": a, "b": b, "d": d, "P": P, "T": T,
        "marked": sum(marked),
        "listed": len(listed),
        "listed_expected": P * (2 * mark_prob - mark_prob ** 2),
        "partial_comps": partial_comps,
        "forest_edges": len(forest_rows),
        "draws": n_draws, "self_draws": self_draws, "dup_rows": dup_rows,
        "draw_rows": len(draw_rows), "stair_visits": stair_visits,
        "rows_all": len(rows_all),
    }
    if exact_partition:
        result["R_kernel_all"], result["nullity_all"] = partition_R(rows_all)
        if ablations:
            result["R_kernel_draws"], _ = partition_R(draw_rows)
            result["R_kernel_forest"], _ = partition_R(
                forest_rows if use_forest else [])
            result["R_direct_all"] = direct_R(
                (direct_pairs if use_forest else []) + draw_pairs)
            result["R_direct_draws"] = direct_R(draw_pairs)

    # Randomised fingerprint refinement exactly as in Algorithm 2:
    # append one kernel component at a time, verify groups, <= max_dims.
    H = 2 ** max(7, 2 * (1 + math.floor(math.log2(max(n, 2)))))
    primes = _primes_in(H, 2 * H)
    fingerprints = {z: () for z in cells}
    dims_used = 0
    verify_checks = 0
    R_rand = P
    passed = False
    for h in range(1, max_dims + 1):
        p = forced_prime if forced_prime else rng.choice(primes)
        basis = nullspace_basis(rows_all, d, p)
        coeffs = [rng.randrange(p) for _ in basis]
        f = [sum(c * vec[t] for c, vec in zip(coeffs, basis)) % p
             for t in range(d)]
        groups = defaultdict(list)
        for z in cells:
            fingerprints[z] = fingerprints[z] + ((f[z[0]] + f[a + z[1]]) % p,)
            groups[fingerprints[z]].append(z)
        dims_used = h
        ok = True
        for members in groups.values():
            first = sums[members[0]]
            for z in members[1:]:
                verify_checks += 1
                if sums[z] != first:
                    ok = False
        if ok:
            R_rand = len(groups)
            passed = True
            break
    result.update({"R_rand": R_rand, "dims_used": dims_used,
                   "verify_checks": verify_checks, "passed": passed,
                   "H": H})
    # Final sort of representatives (mergesort comparison count at R).
    final_comps = int(R_rand * math.ceil(math.log2(max(R_rand, 2))))
    result["final_comps_est"] = final_comps
    result["total_comps"] = (partial_comps + verify_checks + final_comps)
    return result


def gap_indistinguishable():
    """X=(0,1), Y=(0,b): same pair-sum order for b=3/2 and b=3, but the
    two gaps swap order -- pair-sum comparisons cannot see gap order."""
    out = {}
    for b in (1.5, 3.0):
        X, Y = [0, 1], [0, b]
        order = [s for s, _, _ in sorted_pairs(X, Y)]
        gaps = [order[t + 1] - order[t] for t in range(3)]
        out[b] = {"order": order, "gaps": gaps}
    return out
