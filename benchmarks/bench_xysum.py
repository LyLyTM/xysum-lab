"""Benchmarks for xysum-lab: support-sensitive X+Y sorting.

Run: python3 benchmarks/bench_xysum.py
All counts are exact (comparisons / records / representatives), medians
over seeds where randomised.
"""

import math
import random
import statistics
import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from xysum_lab.core import (
    balanced_merge, fam_ap, fam_blocks, fam_distinct, fam_duplicates,
    fam_original, fam_outliers, fam_random_range, fam_scales,
    fam_symmetric, forest_kernel, heap_merge, mergesort_count, oracle,
    sorted_pairs, theorem1_bounds,
)


def med(vals):
    return statistics.median(vals)


def fk(X, Y, seeds, **kw):
    return [forest_kernel(X, Y, random.Random(1000 + s), **kw)
            for s in range(seeds)]


def main():
    print("== 1. Families at n=128: support S vs N ==")
    fams = [("ap", fam_ap(128)), ("blocks", fam_blocks(128)),
            ("symmetric", fam_symmetric(64)), ("original", fam_original(128)),
            ("scales", fam_scales(128)), ("distinct", fam_distinct(128)),
            ("random[0,512)", fam_random_range(128, 512, random.Random(1)))]
    for name, (X, Y) in fams:
        oc = oracle(X, Y)
        print(f"{name:16s} S={oc['S']:6d} N={oc['N']} S/N={oc['S']/oc['N']:.3f} "
              f"redundant={oc['redundant']:6d} equalities={oc['equalities']:8d} "
              f"max_mult={oc['max_mult']}")

    print("\n== 2. Balanced merge vs heap vs full sort (comparisons/steps) ==")
    for name, mk in [("ap", fam_ap), ("symmetric", lambda n: fam_symmetric(n // 2)),
                     ("original", fam_original), ("scales", fam_scales),
                     ("distinct", fam_distinct)]:
        for n in (64, 128, 256):
            X, Y = mk(n)
            oc = oracle(X, Y)
            bm = balanced_merge(X, Y)
            hm = heap_merge(X, Y)
            _, full = mergesort_count(sorted_pairs(X, Y))
            print(f"{name:10s} n={n:4d} S={oc['S']:6d} balanced_steps={bm['steps']:7d} "
                  f"records={bm['records_read']:7d} heap={hm['comparisons']:7d} "
                  f"fullsort={full:7d} N={oc['N']}")

    print("\n== 3. Orientation (Example 1): records read, X-rows vs Y-rows ==")
    for name, (X, Y) in [("original128", fam_original(128)),
                         ("original256", fam_original(256)),
                         ("symmetric128", fam_symmetric(64)),
                         ("symmetric256", fam_symmetric(128))]:
        fwd = balanced_merge(X, Y)
        rev = balanced_merge(Y, X)
        print(f"{name:14s} S={oracle(X, Y)['S']:6d} fwd={fwd['records_read']:7d} "
              f"rev={rev['records_read']:7d} fwd_levels={fwd['per_level'][:4]} "
              f"rev_levels={rev['per_level'][:4]}")

    print("\n== 4. Theorem 1 bounds vs actual records read (n=128) ==")
    for name, (X, Y) in fams:
        bm = balanced_merge(X, Y)
        tb = theorem1_bounds(X, Y)
        print(f"{name:16s} records={bm['records_read']:7d} "
              f"bound_rv={tb['bound_rv']:9.0f} bound_S={tb['bound_s']:9.0f} "
              f"records/bound_S={bm['records_read']/tb['bound_s']:.2f}")

    print("\n== 5. Unknown outliers on AP base (n=256, Corollary 1) ==")
    for k in (0, 2, 4, 8, 16, 32, 64):
        rows = []
        for s in range(5):
            X, Y = fam_outliers(256, k, random.Random(s))
            rows.append((oracle(X, Y)["S"], balanced_merge(X, Y)["steps"],
                         heap_merge(X, Y)["comparisons"]))
        print(f"k={k:3d} S={med([r[0] for r in rows]):8.0f} "
              f"balanced_steps={med([r[1] for r in rows]):8.0f} "
              f"heap={med([r[2] for r in rows]):8.0f} N=65536")

    print("\n== 6. Forest effect, matched samples (median of 5 seeds) ==")
    for name, (X, Y) in [("ap128", fam_ap(128)), ("blocks128", fam_blocks(128)),
                         ("symmetric128", fam_symmetric(64)),
                         ("original128", fam_original(128)),
                         ("scales128", fam_scales(128)),
                         ("scales256", fam_scales(256)),
                         ("distinct64", fam_distinct(64))]:
        oc = oracle(X, Y)
        rs = fk(X, Y, 5)
        print(f"{name:14s} S={oc['S']:6d} N={oc['N']:6d} "
              f"R_draws_only={med([r['R_kernel_draws'] for r in rs]):8.0f} "
              f"R_forest+draws={med([r['R_kernel_all'] for r in rs]):8.0f} "
              f"R_forest_only={med([r['R_kernel_forest'] for r in rs]):8.0f} "
              f"listed={med([r['listed'] for r in rs]):7.0f} "
              f"edges={med([r['forest_edges'] for r in rs]):5.0f} "
              f"dims={med([r['dims_used'] for r in rs]):.0f}")

    print("\n== 7. Draw batch size sweep (scales128, median of 5) ==")
    X, Y = fam_scales(128)
    print(f"S={oracle(X, Y)['S']}")
    for mult in (0, 0.5, 1, 2, 4, 8, 16):
        rs = fk(X, Y, 5, draws_mult=mult)
        print(f"draws={mult:5.1f}d R_forest+draws={med([r['R_kernel_all'] for r in rs]):8.0f} "
              f"R_draws_only={med([r['R_kernel_draws'] for r in rs]):8.0f} "
              f"self={med([r['self_draws'] for r in rs]):5.0f} "
              f"dup={med([r['dup_rows'] for r in rs]):5.0f}")

    print("\n== 8. Marking rate sweep (scales128, median of 5) ==")
    for mp in (0.0, 1/16, 1/8, 1/4, 1/2, 1.0):
        rs = fk(X, Y, 5, mark_prob=mp, ablations=False)
        print(f"mark_prob={mp:.4f} listed={med([r['listed'] for r in rs]):7.0f} "
              f"edges={med([r['forest_edges'] for r in rs]):5.0f} "
              f"R={med([r['R_kernel_all'] for r in rs]):8.0f} "
              f"partial_comps={med([r['partial_comps'] for r in rs]):8.0f} "
              f"total_comps={med([r['total_comps'] for r in rs]):8.0f}")

    print("\n== 9. Direct merging vs kernel, same sample (median of 5) ==")
    for name, (X2, Y2) in [("scales128", fam_scales(128)),
                           ("ap128", fam_ap(128)),
                           ("symmetric128", fam_symmetric(64))]:
        oc = oracle(X2, Y2)
        rs = fk(X2, Y2, 5)
        red = oc["redundant"]
        rd = med([r["R_direct_all"] for r in rs])
        rk = med([r["R_kernel_all"] for r in rs])
        print(f"{name:14s} S={oc['S']:6d} N={oc['N']:6d} R_direct={rd:8.0f} "
              f"R_kernel={rk:8.0f} redundancy_removed direct={(oc['N']-rd)/red:.3f} "
              f"kernel={(oc['N']-rk)/red:.3f}")

    print("\n== 10. Fingerprint prime size / dimensions ==")
    X3, Y3 = fam_ap(64)
    for p in (2, 3, 5, 101, None):
        rs = fk(X3, Y3, 5, forced_prime=p, ablations=False)
        print(f"ap64 prime={p} dims={med([r['dims_used'] for r in rs]):.0f} "
              f"passed={sum(r['passed'] for r in rs)}/5 "
              f"R_rand={med([r['R_rand'] for r in rs]):6.0f} S={oracle(X3, Y3)['S']}")
    rs = fk(*fam_scales(64), 20, ablations=False)
    dims = [r["dims_used"] for r in rs]
    print(f"scales64 normal primes: dims histogram "
          f"1:{dims.count(1)} 2:{dims.count(2)} 3+:{sum(1 for d in dims if d >= 3)} "
          f"verify_checks median={med([r['verify_checks'] for r in rs]):.0f}")

    print("\n== 11. Excess R-S scaling vs n^(7/4) (median of 5) ==")
    for name, mk, ns in [("scales", fam_scales, (32, 64, 128, 256)),
                         ("symmetric", lambda n: fam_symmetric(n // 2),
                          (32, 64, 128, 256)),
                         ("ap", fam_ap, (32, 64, 128, 256))]:
        for n in ns:
            X4, Y4 = mk(n)
            oc = oracle(X4, Y4)
            rs = fk(X4, Y4, 5, ablations=False)
            excess = med([r["R_kernel_all"] for r in rs]) - oc["S"]
            print(f"{name:10s} n={n:4d} S={oc['S']:6d} excess={excess:8.0f} "
                  f"n^1.75={n**1.75:9.0f} excess/n^1.75={excess/n**1.75:.3f}")

    print("\n== 12. Total comparison accounting vs heap/balanced (n=128) ==")
    for name, (X5, Y5) in [("ap", fam_ap(128)), ("symmetric", fam_symmetric(64)),
                           ("scales", fam_scales(128)),
                           ("distinct", fam_distinct(128))]:
        rs = fk(X5, Y5, 5, ablations=False)
        print(f"{name:10s} S={oracle(X5, Y5)['S']:6d} "
              f"forest_total={med([r['total_comps'] for r in rs]):8.0f} "
              f"partial_share={med([r['partial_comps']/r['total_comps'] for r in rs]):.2f} "
              f"heap={heap_merge(X5, Y5)['comparisons']:8d} "
              f"balanced_steps={balanced_merge(X5, Y5)['steps']:8d}")

    print("\n== 13. Draw waste and equality weighting (n=128) ==")
    for name, (X6, Y6) in [("ap", fam_ap(128)), ("scales", fam_scales(128)),
                           ("distinct", fam_distinct(128)),
                           ("random[0,512)",
                            fam_random_range(128, 512, random.Random(1)))]:
        oc = oracle(X6, Y6)
        rs = fk(X6, Y6, 5, ablations=False)
        hit = sum(m * m for m in oc["mult"].values()) / oc["N"] ** 2
        print(f"{name:16s} draws={rs[0]['draws']} self={med([r['self_draws'] for r in rs]):5.0f} "
              f"dup={med([r['dup_rows'] for r in rs]):5.0f} "
              f"rows={med([r['draw_rows'] for r in rs]):5.0f} "
              f"equalities/redundant={oc['equalities']/max(oc['redundant'],1):7.1f} "
              f"P(same class)={hit:.4f}")

    print("\n== 14. Interleaving copies: excess distribution (scales128) ==")
    X7, Y7 = fam_scales(128)
    S7 = oracle(X7, Y7)["S"]
    excess = sorted(r["R_kernel_all"] - S7
                    for r in fk(X7, Y7, 30, ablations=False))
    print(f"excess min={excess[0]} q25={excess[7]} median={excess[15]} "
          f"q75={excess[22]} max={excess[-1]}")
    rng = random.Random(0)
    for c in (1, 2, 4, 8):
        mins = [min(rng.choice(excess) for _ in range(c))
                for _ in range(2000)]
        print(f"copies={c} E[min excess]={statistics.mean(mins):.1f} "
              f"P(min=0)={sum(1 for m in mins if m == 0)/len(mins):.3f}")

    print("\n== 15. Duplicate values: dedup shrinks the grid (n=128) ==")
    for distinct in (4, 8, 16, 32, 64):
        X8, Y8 = fam_duplicates(128, distinct, random.Random(4))
        oc = oracle(X8, Y8)
        rs = fk(X8, Y8, 3, ablations=False)
        print(f"distinct~{distinct:3d} a={rs[0]['a']:3d} b={rs[0]['b']:3d} "
              f"P={rs[0]['P']:6d} N=16384 S={oc['S']:5d} "
              f"R={med([r['R_kernel_all'] for r in rs]):6.0f}")

    print("\n== 16. Random-range span sweep (n=128): S transition ==")
    for span in (16, 64, 256, 1024, 4096, 16384, 65536):
        X9, Y9 = fam_random_range(128, span, random.Random(6))
        oc = oracle(X9, Y9)
        rs = fk(X9, Y9, 3, ablations=False)
        print(f"span={span:6d} S={oc['S']:6d} balanced_steps="
              f"{balanced_merge(X9, Y9)['steps']:7d} "
              f"heap={heap_merge(X9, Y9)['comparisons']:7d} "
              f"R={med([r['R_kernel_all'] for r in rs]):7.0f}")

    print("\n== 17. Staircase scan cost per draw (n=128) ==")
    for name, (Xa, Ya) in [("ap", fam_ap(128)), ("scales", fam_scales(128)),
                           ("distinct", fam_distinct(128))]:
        rs = fk(Xa, Ya, 3, ablations=False)
        print(f"{name:10s} visits/draw="
              f"{med([r['stair_visits']/r['draws'] for r in rs]):6.1f} "
              f"d={rs[0]['d']} verify_checks="
              f"{med([r['verify_checks'] for r in rs]):7.0f}")


if __name__ == "__main__":
    main()
