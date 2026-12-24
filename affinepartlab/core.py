"""Census exact cho phan hoach affine cua khong gian vector huu han F_q^n.

Cam hung tu abstract cua Yuriy Tarannikov, "Extremal affine partitions of
finite vector spaces" (arXiv:2612.39061, nop 23/12/2026). Chi doc abstract:
lab khong tai lap chung minh phan loai hay cong thuc tiem can cua tac gia.

Mo hinh lab tu dinh nghia tuong minh:
- Diem cua F_q^n la tuple do dai n tren range(q), danh chi so theo thu tu
  tu dien; mot tap diem la bitmask nguyen tren q^n diem.
- Khong gian con tuyen tinh duoc liet ke bang bao dong span (frozenset diem),
  khong gian con affine la cac lop ke b + L; moi khoi ghi (mask, dim, L).
- Phan hoach la phu roi (exact cover) cua toan bo diem boi cac khoi affine
  khac rong; census dem bang DP tren mask con lai (chon diem thap nhat chua
  phu) voi trang thai phu la giao cac huong L_i da chon, nen phan phoi chung
  cua (so khoi s, ho so chieu, dim giao huong) la exact, khong lay mau.
- Slack cua phan hoach: s - 1 - (q-1)*(n - dim giao L_i); bat dang thuc cua
  tac gia noi slack >= 0, dang thuc khi slack = 0.
- c_q(n,m): so phan hoach khong thu tu cua F_q^n thanh q^m khoi affine deu
  co doi chieu m (dim n-m), dem exact bang DP mask.
- Xay dung fractal de quy (the coordinate): khoi cua F_q^{N_q(m)} voi
  N_q(m) = (q^m-1)/(q-1), kiem chung truc tiep la phan hoach doi chieu m
  voi giao huong bang 0.
- Qua trinh gop (merge): tu phan hoach diem don, gop hai khoi neu hop la
  khong gian affine thuc su (dim < n); trang thai ket thuc la noi khong con
  cap nao gop duoc.
Moi so la so nguyen/Fraction, thu vien chuan thuan.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
import random


def points(q, n):
    return list(product(range(q), repeat=n))


def dim_of(q, size):
    d = 0
    while q ** d < size:
        d += 1
    assert q ** d == size
    return d


def linear_subspaces(q, n):
    """Moi khong gian con tuyen tinh cua F_q^n, dang frozenset diem."""
    pts = points(q, n)
    zero = tuple([0] * n)
    seen = {frozenset([zero])}
    frontier = list(seen)
    while frontier:
        new = []
        for S in frontier:
            for v in pts:
                if v in S:
                    continue
                T = frozenset(
                    tuple((a + k * b) % q for a, b in zip(s, v))
                    for s in S for k in range(q)
                )
                if T not in seen:
                    seen.add(T)
                    new.append(T)
        frontier = new
    return seen


def affine_subspaces(q, n):
    """Dict mask -> (dim, huong frozenset) cho moi khong gian con affine."""
    pts = points(q, n)
    idx = {p: i for i, p in enumerate(pts)}
    out = {}
    for S in linear_subspaces(q, n):
        dim = dim_of(q, len(S))
        reps = set()
        for b in pts:
            coset = frozenset(
                tuple((x + y) % q for x, y in zip(b, s)) for s in S
            )
            if coset in reps:
                continue
            reps.add(coset)
            mask = 0
            for p in coset:
                mask |= 1 << idx[p]
            out[mask] = (dim, S)
    return out


def _by_point(q, n, blocks):
    """blocks: iterable (mask, dim, huong). Tra ve danh sach theo diem."""
    by = [[] for _ in range(q ** n)]
    for mask, dim, S in blocks:
        m = mask
        while m:
            b = m & -m
            by[b.bit_length() - 1].append((mask, dim, S))
            m ^= b
    return by


def census(q, n):
    """Phan phoi exact Counter{(s, ho_so_chieu, dim_giao): so_phan_hoach}.

    ho_so_chieu la tuple dem khoi theo chieu (chi so = chieu khoi, cat duoi
    o chieu lon nhat co mat). DP tren (mask con lai, giao huong hien tai).
    """
    am = affine_subspaces(q, n)
    by = _by_point(q, n, [(mask, dim, S) for mask, (dim, S) in am.items()])
    full = (1 << (q ** n)) - 1

    @lru_cache(maxsize=None)
    def rec(mask, inter):
        if mask == 0:
            return Counter({(0, (), inter): 1})
        b = (mask & -mask).bit_length() - 1
        out = Counter()
        for sub, dim, S in by[b]:
            if sub & ~mask:
                continue
            ni = S if inter is None else (inter & S)
            for (s, prof, fi), c in rec(mask ^ sub, ni).items():
                p = list(prof)
                while len(p) <= dim:
                    p.append(0)
                p[dim] += 1
                out[(s + 1, tuple(p), fi)] += c
        return out

    raw = rec(full, None)
    out = Counter()
    for (s, prof, fi), c in raw.items():
        out[(s, prof, dim_of(q, len(fi)))] += c
    return out


def slack(q, n, s, dint):
    return s - 1 - (q - 1) * (n - dint)


def slack_distribution(q, n, cen=None):
    cen = census(q, n) if cen is None else cen
    out = Counter()
    for (s, prof, dint), c in cen.items():
        out[slack(q, n, s, dint)] += c
    return out


def equality_types(q, n, cen=None):
    cen = census(q, n) if cen is None else cen
    return Counter({
        (s, prof, dint): c
        for (s, prof, dint), c in cen.items()
        if slack(q, n, s, dint) == 0
    })


def list_partitions(q, n, max_blocks=None):
    """Liet ke tuong minh moi phan hoach (chi dung khi tong so nho).

    Tra ve danh sach cac tuple khoi (mask, dim, huong), khoi sap theo diem
    thap nhat cua khoi.
    """
    am = affine_subspaces(q, n)
    by = _by_point(q, n, [(mask, dim, S) for mask, (dim, S) in am.items()])
    full = (1 << (q ** n)) - 1
    out = []

    def rec(mask, chosen):
        if mask == 0:
            out.append(tuple(chosen))
            return
        if max_blocks is not None and len(chosen) >= max_blocks:
            return
        b = (mask & -mask).bit_length() - 1
        for sub, dim, S in by[b]:
            if sub & ~mask:
                continue
            chosen.append((sub, dim, S))
            rec(mask ^ sub, chosen)
            chosen.pop()

    rec(full, [])
    return out


def direction_pattern(partition):
    """Ho so lap huong: tuple sap giam cua so khoi dung chung mot huong."""
    return tuple(sorted(Counter(S for _, _, S in partition).values(),
                         reverse=True))


def homog_count(q, n, m):
    """c_q(n,m): phan hoach thanh q^m khoi affine doi chieu m."""
    am = affine_subspaces(q, n)
    blocks = [mask for mask, (dim, S) in am.items() if dim == n - m]
    by = [[] for _ in range(q ** n)]
    for mask in blocks:
        mm = mask
        while mm:
            b = mm & -mm
            by[b.bit_length() - 1].append(mask)
            mm ^= b
    full = (1 << (q ** n)) - 1

    @lru_cache(maxsize=None)
    def rec(mask):
        if mask == 0:
            return 1
        b = (mask & -mask).bit_length() - 1
        return sum(rec(mask ^ sub) for sub in by[b] if not sub & ~mask)

    return rec(full)


def homog_dint_distribution(q, n, m):
    """Counter{dim giao huong: so phan hoach doi chieu m} (n nho)."""
    am = affine_subspaces(q, n)
    blocks = [(mask, dim, S) for mask, (dim, S) in am.items() if dim == n - m]
    by = _by_point(q, n, blocks)
    full = (1 << (q ** n)) - 1

    @lru_cache(maxsize=None)
    def rec(mask, inter):
        if mask == 0:
            return Counter({inter: 1})
        b = (mask & -mask).bit_length() - 1
        out = Counter()
        for sub, dim, S in by[b]:
            if sub & ~mask:
                continue
            ni = S if inter is None else (inter & S)
            for fi, c in rec(mask ^ sub, ni).items():
                out[fi] += c
        return out

    raw = rec(full, None)
    out = Counter()
    for fi, c in raw.items():
        out[dim_of(q, len(fi))] += c
    return out


def n_extremal(q, m):
    """N_q(m) = (q^m - 1)/(q - 1) theo abstract."""
    return (q ** m - 1) // (q - 1)


def fractal_blocks(q, m):
    """Xay dung de quy phan hoach cuc tri cua F_q^{N_q(m)}.

    Tra ve (N, danh sach khoi) moi khoi la frozenset diem tuple do dai N.
    De quy: toa do (t, y_0, ..., y_{q-1}), moi y_i trong F_q^{N_q(m-1)};
    khoi (i, B) gom diem co t = i, y_i thuoc khoi B cua phan hoach con,
    cac y_j (j != i) tu do. Co so m = 1: N = 1, khoi la q diem cua F_q.
    """
    if m == 1:
        return 1, [frozenset({(a,)}) for a in range(q)]
    nsub, sub = fractal_blocks(q, m - 1)
    N = 1 + q * nsub
    sub_points = points(q, nsub)
    blocks = []
    for i in range(q):
        for B in sub:
            pts = set()
            others = [sub_points] * q
            for combo in product(*others):
                if combo[i] not in B:
                    continue
                flat = [i]
                for part in combo:
                    flat.extend(part)
                pts.add(tuple(flat))
            blocks.append(frozenset(pts))
    return N, blocks


def rank_q(vectors, q):
    """Hang tren F_q (q nguyen to) bang khu Gauss."""
    rows = [list(v) for v in vectors]
    rank = 0
    if not rows:
        return 0
    ncol = len(rows[0])
    for col in range(ncol):
        piv = None
        for i in range(rank, len(rows)):
            if rows[i][col] % q:
                piv = i
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], -1, q)
        rows[rank] = [(x * inv) % q for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col] % q:
                f = rows[i][col]
                rows[i] = [(a - f * b) % q for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def block_direction(q, B):
    """Huong cua khoi B (frozenset diem) neu B affine, nguoc lai None.

    B affine chieu d khi va chi khi |B| = q^d va moi hieu x - b0 nam trong
    mot khong gian con chieu d (hang cua cac hieu bang d).
    """
    B = list(B)
    if not B:
        return None
    d = 0
    while q ** d < len(B):
        d += 1
    if q ** d != len(B):
        return None
    b0 = B[0]
    diffs = [tuple((x - y) % q for x, y in zip(p, b0)) for p in B]
    if rank_q(diffs, q) != d:
        return None
    # huong = bao dong span cua cac hieu (liet ke khi d nho)
    L = {tuple([0] * len(b0))}
    for v in diffs:
        L = {tuple((a + k * b) % q for a, b in zip(s, v))
             for s in L for k in range(q)}
        if len(L) == q ** d:
            break
    if len(L) != q ** d:
        return None
    if {tuple((x + y) % q for x, y in zip(b0, s)) for s in L} != set(B):
        return None
    return frozenset(L)


def check_partition(q, n, blocks):
    """Kiem chung blocks (frozenset diem) la phan hoach affine cua F_q^n.

    Tra ve (dim tung khoi, dim giao huong). Nem AssertionError neu sai.
    """
    seen = set()
    dims = []
    inter = None
    for B in blocks:
        L = block_direction(q, B)
        assert L is not None, "khoi khong phai khong gian affine"
        assert not (seen & set(B)), "khoi chong nhau"
        seen |= set(B)
        dims.append(dim_of(q, len(B)))
        inter = L if inter is None else (inter & L)
    assert seen == set(points(q, n)), "chua phu het"
    return dims, dim_of(q, len(inter))


def merge_terminals(q, n):
    """Trang thai ket thuc cua qua trinh gop tu phan hoach diem don.

    Gop hai khoi neu hop la khong gian affine thuc su (dim < n). Tra ve
    (Counter{(s, ho_so_chieu, dim_giao): so_trang_thai_ket_thuc},
     tong so day gop toi da, Counter{s: so day ket thuc tai s}).
    """
    am = affine_subspaces(q, n)
    start = frozenset(1 << i for i in range(q ** n))

    @lru_cache(maxsize=None)
    def rec(state):
        blocks = sorted(state)
        moves = []
        for i in range(len(blocks)):
            for j in range(i + 1, len(blocks)):
                u = blocks[i] | blocks[j]
                if u in am and am[u][0] < n:
                    moves.append(frozenset(
                        [u] + [b for k, b in enumerate(blocks)
                               if k != i and k != j]))
        if not moves:
            prof = [0] * n
            inter = None
            for b in blocks:
                dim, S = am[b]
                prof[dim] += 1
                inter = S if inter is None else (inter & S)
            while prof and prof[-1] == 0:
                prof.pop()
            return frozenset([state]), 1, Counter({len(blocks): 1})
        terms = set()
        seqs = 0
        seq_by_s = Counter()
        for nxt in moves:
            t, sq, ss = rec(nxt)
            seqs += sq
            seq_by_s.update(ss)
            terms |= t
        return frozenset(terms), seqs, seq_by_s

    term_states, seqs, seq_by_s = rec(start)
    terms = Counter()
    for state in term_states:
        prof = [0] * n
        inter = None
        for b in state:
            dim, S = am[b]
            prof[dim] += 1
            inter = S if inter is None else (inter & S)
        while prof and prof[-1] == 0:
            prof.pop()
        terms[(len(state), tuple(prof), dim_of(q, len(inter)))] += 1
    return terms, seqs, seq_by_s


def greedy_merge_trial(q, n, rng):
    """Mot lan gop ngau nhien toi khi ket; tra ve so khoi cuoi."""
    am = affine_subspaces(q, n)
    blocks = [1 << i for i in range(q ** n)]
    while True:
        moves = []
        for i in range(len(blocks)):
            for j in range(i + 1, len(blocks)):
                u = blocks[i] | blocks[j]
                if u in am and am[u][0] < n:
                    moves.append((i, j, u))
        if not moves:
            return len(blocks)
        i, j, u = rng.choice(moves)
        blocks = [u] + [b for k, b in enumerate(blocks) if k != i and k != j]


def ratio_c(q, n, m):
    """c_q(n,m) / q^{N_q(m) n} dang Fraction exact."""
    return Fraction(homog_count(q, n, m), q ** (n_extremal(q, m) * n))
