"""10 bang census exact cho affinepart-lab. Chay: python3 -m benchmarks.bench"""

import random
import time
from collections import Counter
from fractions import Fraction

from affinepartlab.core import (
    affine_subspaces, census, check_partition, direction_pattern,
    equality_types, fractal_blocks, greedy_merge_trial, homog_count,
    homog_dint_distribution, list_partitions, merge_terminals, n_extremal,
    ratio_c, slack, slack_distribution,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. So khong gian con affine theo chieu")
    for q, n in [(2, 3), (2, 4), (3, 2), (3, 3)]:
        am = affine_subspaces(q, n)
        by_dim = Counter(d for d, _ in am.values())
        print(f"F_{q}^{n}: tong {len(am)}, theo chieu "
              f"{[by_dim[d] for d in range(n + 1)]}")

    table("2. Census phan hoach: tong so, phan phoi slack, ti le dang thuc")
    censuses = {}
    for q, n in [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3)]:
        cen = census(q, n)
        censuses[(q, n)] = cen
        tot = sum(cen.values())
        sd = slack_distribution(q, n, cen)
        mean = Fraction(sum(s * c for s, c in sd.items()), tot)
        print(f"F_{q}^{n}: tong {tot}, slack min {min(sd)}, "
              f"dang thuc {sd[0]} ({sd[0] / tot:.4%}), "
              f"slack trung binh {float(mean):.4f}")
        print(f"   phan phoi slack: {sorted(sd.items())}")

    table("3. Kieu dang thuc (s, ho so chieu, dim giao huong): so phan hoach")
    for q, n in [(2, 3), (2, 4), (3, 2), (3, 3)]:
        eq = equality_types(q, n, censuses[(q, n)])
        print(f"F_{q}^{n}: " + "; ".join(
            f"s={s} prof={prof} dint={d}: {c}"
            for (s, prof, d), c in sorted(eq.items())))

    table("4. Huong cua phan hoach 4 duong thang F_2^3 (c_2(3,2) = 105)")
    parts = [p for p in list_partitions(2, 3)
             if len(p) == 4 and all(d == 1 for _, d, _ in p)]
    pats = Counter(direction_pattern(p) for p in parts)
    for pat, c in sorted(pats.items()):
        print(f"   ho so lap huong {pat}: {c}")

    table("5. c_2(n,2) va ti le so voi q^(N n), N=3; gioi han tac gia 7/12")
    for n in range(2, 7):
        print(f"   n={n}: c={homog_count(2, n, 2)}, "
              f"ti le={float(ratio_c(2, n, 2)):.6f} (7/12={7/12:.6f})")

    table("6. c_2(n,3), N=7; gioi han tac gia 61/9216")
    for n in range(3, 5):
        print(f"   n={n}: c={homog_count(2, n, 3)}, "
              f"ti le={float(ratio_c(2, n, 3)):.6f} "
              f"(61/9216={61/9216:.6f})")

    table("7. c_3(n,1) (chi lop song song?) va c_3(n,2), N=4")
    for n in range(1, 5):
        print(f"   c_3({n},1)={homog_count(3, n, 1)}, "
              f"(3^n-1)/2={(3 ** n - 1) // 2}, "
              f"ti le={float(ratio_c(3, n, 1)):.6f}")
    for n in range(2, 4):
        print(f"   c_3({n},2)={homog_count(3, n, 2)}, "
              f"ti le={float(ratio_c(3, n, 2)):.6f}")

    table("8. Dim giao huong cua phan hoach doi chieu m (sac tai n=N)")
    for q, n, m in [(2, 3, 2), (2, 4, 2), (2, 5, 2), (2, 4, 3),
                    (3, 3, 1), (3, 3, 2)]:
        dist = homog_dint_distribution(q, n, m)
        print(f"   q={q} n={n} m={m} (N={n_extremal(q, m)}, "
              f"n-N={n - n_extremal(q, m)}): {sorted(dist.items())}")

    table("9. Xay dung fractal cuc tri: kiem chung phan hoach + slack")
    for q, m in [(2, 2), (2, 3), (3, 1), (3, 2)]:
        N, blocks = fractal_blocks(q, m)
        dims, dint = check_partition(q, N, blocks)
        print(f"   q={q} m={m}: N={N}, {len(blocks)} khoi chieu "
              f"{sorted(set(dims))}, dint={dint}, "
              f"slack={slack(q, N, len(blocks), dint)}")

    table("10. Qua trinh gop tu diem don (khoi thuc su dim<n)")
    terms, seqs, by_s = merge_terminals(2, 3)
    print(f"   F_2^3 exact: trang thai ket thuc {sorted(terms.items())}, "
          f"{seqs} day gop toi da, ket thuc theo s {sorted(by_s.items())}")
    terms, seqs, by_s = merge_terminals(3, 2)
    print(f"   F_3^2 exact: trang thai ket thuc {sorted(terms.items())}, "
          f"{seqs} day gop (ket ngay tu dau)")
    rng = random.Random(20261224)
    dist = Counter(greedy_merge_trial(2, 4, rng) for _ in range(500))
    print(f"   F_2^4 gop ngau nhien 500 lan (seed co dinh), s cuoi: "
          f"{sorted(dist.items())}")

    print(f"\nTong thoi gian: {time.time() - t0:.1f} giay")


if __name__ == "__main__":
    main()
