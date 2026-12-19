"""Certified enclosure for the least oxygen separation on Cu4O12.

Uses NumPy, SciPy and SymPy. Run without disabling assertions.
Adapted from Jiewen Wang, wjw12/openrsi-cu4o12, cluster.py and certify.py,
commit 17b476ab2a958f001564f6b06419c5005409b949. Changes include the two
new parameter points, tighter tolerances, exact integer operator assembly,
the simultaneous lift and the interpolation checks.
"""

import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
from math import comb
from decimal import Decimal
from multiprocessing import Pool
from functools import lru_cache
from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix, kron, eye
from scipy.sparse.linalg import eigsh

cu = [(0, 0), (0, 2), (2, 0), (2, 2)]
oxy = sorted(
    {(x + i, y + j) for x, y in cu for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1))}
)
sites = cu + oxy
pd, pp, ax = [], [], []
for k, (x, y) in enumerate(cu):
    nbr = []
    for i, (u, v) in enumerate(oxy, 4):
        if abs(x - u) + abs(y - v) == 1:
            pd.append((k, i, x + y - u - v))
            nbr.append((i, x == u, x + y - u - v))
    for (i, h, s), (j, o, t) in combinations(nbr, 2):
        (ax if h == o else pp).append((i, j, s * t if h == o else -s * t))
assert [len(e) for e in (pd, pp, ax)] == [16, 16, 8]


@lru_cache(None)
def basis(n):
    return [sum(1 << i for i in occ) for occ in combinations(range(16), n)]


@lru_cache(None)
def create(n, i):
    dst = {s: k for k, s in enumerate(basis(n + 1))}
    bit = 1 << i
    e = [
        (dst[s | bit], k, (-1) ** ((s & (bit - 1)).bit_count()))
        for k, s in enumerate(basis(n))
        if not s & bit
    ]
    r, c, v = zip(*e)
    return csr_matrix((v, (r, c)), shape=(len(dst), len(basis(n))), dtype=np.int64)


@lru_cache(None)
def hops(n):
    ops = []
    for edges in (pp, pd, ax):
        a = sum(s * create(n - 1, i) @ create(n - 1, j).T for i, j, s in edges)
        ops.append(a + a.T)
    return ops


@lru_cache(None)
def operators(N):
    n, m = (N + 1) // 2, N // 2
    na, nb = len(basis(n)), len(basis(m))
    h = [
        kron(l, eye(nb, dtype=np.int64), format="csr")
        + kron(eye(na, dtype=np.int64), r, format="csr")
        for l, r in zip(hops(n), hops(m))
    ]

    def occ(k):
        return (np.array(basis(k))[:, None] >> np.arange(16)) & 1

    u, v = occ(n), occ(m)
    counts = (u[:, None, :] + v[None, :, :]).reshape(-1, 16)
    double = (u[:, None, :] * v[None, :, :]).reshape(-1, 16)
    cuholes = counts[:, :4].sum(1)
    diag = np.stack(
        [
            -cuholes,
            double[:, :4].sum(1) - cuholes,
            double[:, 4:].sum(1),
            sum(counts[:, i] * counts[:, j] for i, j, _ in pd),
        ]
    ).astype(np.int64)
    raiseop = sum(
        kron(create(n, i), create(m - 1, i).T, format="csr") for i in range(16)
    )
    return diag, h, raiseop


def spec(N, p, seed=243, strict=True):
    di, off, up = operators(N)
    H = sum(a * b for a, b in zip(p[[2, 5, 6]], off))
    H.setdiag(p[[0, 1, 3, 4]] @ di)
    rng = np.random.default_rng(seed)
    k = {3: 4, 4: 8, 5: 5}[N]
    E, Y = eigsh(
        H,
        k=k,
        which="SA",
        ncv=44,
        tol=3e-13 if strict else 3e-10,
        v0=rng.normal(size=H.shape[0]),
    )
    residual = np.linalg.norm(H @ Y - Y * E, axis=0).max()
    orth = np.max(abs(Y.T @ Y - np.eye(k)))
    ms = (N % 2) / 2
    S = np.sqrt((ms + 0.5) ** 2 + ((up @ Y) ** 2).sum(0)) - 0.5
    if strict:
        assert max(residual, orth) < 1e-8 and max(abs(S - np.rint(2 * S) / 2)) < 1e-6, (
            E,
            S,
            residual,
            orth,
        )
    grad = np.empty((k, 7))
    grad[:, [0, 1, 3, 4]] = (Y * Y).T @ di.T
    grad[:, [2, 5, 6]] = np.array([(Y * (A @ Y)).sum(0) for A in off]).T
    return E, S, grad, Y, residual, orth


D = 10**7
S = D * D
rows = [
    "-0.04046602394704 5.88855819878823 0.68000000000000 1.08821910866585 0.35027227791963 1.33500000000000 0.12600000000000",
    "-0.54100000000000 6.53737931906926 0.68000000000000 0.45749599652214 0.06392540126166 1.33500000000000 0.12600000000000",
]


def norminf(A):
    return max(sum(abs(int(z)) for z in row) for row in A)


def inertia(M):
    # Exact leading-minor signs from fraction-free symmetric elimination.
    a = M.astype(object)
    prev = 1
    neg = 0
    for j in range(len(a)):
        p = a[j, j]
        assert type(p) is int and p != 0
        neg += int((p < 0) != (prev < 0))
        tail = a[j + 1 :, j + 1 :] * p - a[j + 1 :, j, None] * a[j, j + 1 :]
        assert not np.any(tail % prev)
        a[j + 1 :, j + 1 :] = tail // prev
        prev = p
    return neg


def slab(U, k):
    idx = np.array([[i for i in range(16) if s >> i & 1] for s in basis(k)])
    choices = list(combinations(range(4), k))
    return np.array([np.linalg.det(U[idx][:, :, c]) for c in choices]).T, choices


def kinetic(p):
    h = np.diag([-int(p[0] + p[1])] * 4 + [0] * 12)
    for rate, edges in zip(p[[2, 5, 6]], (pp, pd, ax)):
        for i, j, s in edges:
            h[i, j] = h[j, i] = s * rate
    return h


def build(p, N):
    d, h, r = operators(N)
    assert np.array_equal(d, d.astype(np.int64)) and d.min() >= -5 and d.max() <= 25
    assert all(np.all(abs(op.data) == 1) for op in [*h, r])
    assert max(np.diff(r.indptr)) <= 5 and max(np.diff(r.tocsc().indptr)) <= 5
    H = sum(int(a) * b.astype(np.int64) for a, b in zip(p[[2, 5, 6]], h))
    K = H.copy()
    K.setdiag(int(p[0] + p[1]) * d[0].astype(np.int64))
    H.setdiag(p[[0, 1, 3, 4]] @ d.astype(np.int64))
    assert np.min(H.diagonal() - K.diagonal()) >= -S
    return H, K, r.astype(np.int64)


def shifted(H, E):
    h = H.copy()
    h.setdiag(H.diagonal() - E)
    assert h.dtype == np.int64 and abs(h).sum(axis=1).max() <= 100 * S
    assert np.diff(h.indptr).max() <= 100
    return h


def split(A):
    hi = A.copy()
    lo = A.copy()
    hi.data = A.data // D
    lo.data = A.data % D
    return hi, lo


def times(A, V):
    # A/S, V/S. Return floor(A V / S), denominator S.
    L, R = split(A)
    x, y = V // D, V % D
    return L @ x + (L @ y + R @ x + (R @ y) // D) // D


def count(H, K, h, N, mu, desired, F=None):
    n = H.shape[0]
    a, b = (N + 1) // 2, N // 2
    lam, U = np.linalg.eigh(h / S)
    assert np.all(np.isfinite(lam)) and np.max(abs(lam)) < 20
    assert -50 * S < mu < 0
    lower = np.floor(lam[:5] * 1000).astype(np.int64) * (S // 1000)
    for j, val in enumerate(lower):
        assert inertia(h - np.eye(16, dtype=np.int64) * val) <= j
    minE = sum(lower[:a]) + sum(lower[:b])
    higher = minE - lower[a - 1] + lower[4]
    low = int(np.min(H.diagonal() - K.diagonal()))
    assert minE + low - mu >= -5 * S and higher + low - mu >= 3 * S // 2
    assert -20 * S <= lower[0] and lower[4] <= 20 * S and min(np.diff(lower)) >= 0
    A, I = slab(U, a)
    B, J = slab(U, b)
    Q = np.rint(D * np.kron(A, B)).astype(np.int64)
    n, r = Q.shape
    assert n <= 67200 and r == comb(4, a) * comb(4, b) <= 36
    assert int(Q.min()) >= -D and int(Q.max()) <= D
    assert np.max(abs(Q.T @ Q)) <= 2 * S
    assert norminf(Q.T @ Q - S * np.eye(r, dtype=np.int64)) < S // 1000
    vals = np.array(
        [round(D * (sum(lam[list(i)]) + sum(lam[list(j)]))) * D for i in I for j in J],
        dtype=np.int64,
    )
    assert int(vals.min()) > -50 * S and int(vals.max()) < 50 * S
    assert higher - vals.max() >= S
    assert abs(K).sum(axis=1).max() <= 100 * S and max(np.diff(K.indptr)) <= 100
    L, R = split(K)
    rem = L @ Q + (R @ Q) // D - Q * (vals // D)
    assert int(rem.min()) > -(10**10) and int(rem.max()) < 10**10
    assert sum(int(x) ** 2 for x in rem.flat) * 10**4 < S**2
    # Generate an approximate inverse on the trial space.
    M = shifted(H, mu)
    A = M / S
    V = Q / D
    if F is None:
        F = np.empty((n, 0), np.int64)
    R = F / D
    X = np.zeros_like(V)
    E = V.copy()
    Z = E.copy()
    rr = (E * E).sum(0)
    for _ in range(52):
        W = A @ Z + 8 * V @ (V.T @ Z) + 3 * R @ (R.T @ Z)
        alpha = rr / (Z * W).sum(0)
        X += alpha * Z
        E -= alpha * W
        z = (E * E).sum(0)
        Z = E + Z * (z / rr)
        rr = z
    X = np.rint(X * D).astype(np.int64)
    assert int(X.min()) >= -D and int(X.max()) <= D
    assert sum(map(int, (X * X).sum(axis=0))) < 16 * S
    L, R = split(M)
    P = Q.T @ X
    assert np.max(abs(P)) <= 4 * S
    # T/D = Q/D - (M/S + 8 Q Q^T/S + 3 F F^T/S) X/D, rounded upward per component to 1/D.
    W = F.T @ X
    assert np.all(abs(W) <= 4 * S)
    T = (
        Q
        - (
            L @ X
            + 8 * (Q @ (P // D))
            + 3 * (F @ (W // D))
            + (R @ X + 8 * (Q @ (P % D)) + 3 * (F @ (W % D))) // D
        )
        // D
    )
    assert int(T.min()) > -(10**5) and int(T.max()) < 10**5
    assert sum(map(int, (T * T).sum(axis=0))) * 10000 < S
    # Refined Rayleigh inverse: sym(Q^T X + X^T T), with error bounded in notes.
    B = P + X.T @ T
    Z = S * np.eye(r, dtype=np.int64) - 4 * (B + B.T)
    margin = np.eye(r, dtype=np.int64) * (S * 6 // 1000)
    cnt = (inertia(Z - margin), inertia(Z + margin))

    assert cnt == (desired, desired)
    return cnt, np.linalg.norm(T) / D


def work(arg):
    case, N = arg
    p = np.array([int(Decimal(x) * S) for x in rows[case].split()], np.int64)
    assert -S <= int(p.min()) and int(p.max()) <= 7 * S
    H, K, R = build(p, N)
    E, spin, _, Y, *_ = spec(N, p / S, seed=6744)
    k = {3: 2, 4: 6, 5: 3}[N]
    cut = round((E[k - 1] + E[k]) * 5000) * (S // 10000)
    assert cut == [[-217556, -270801, -326120], [-221557, -276277, -333372]][case][
        N - 3
    ] * (S // 10000)
    counts, err = count(H, K, kinetic(p), N, cut, k)
    V = np.rint(Y[:, :k] * S).astype(np.int64)
    assert int(V.min()) >= -S and int(V.max()) <= S
    q = V // D
    assert int(q.min()) >= -D and int(q.max()) <= D
    assert np.max(abs(q.T @ q)) <= 2 * S
    assert norminf(q.T @ q - S * np.eye(k, dtype=np.int64)) < S // 1000
    centers = np.rint(E[:k] * S).astype(np.int64)
    labels = np.rint(2 * spin[:k]).astype(int)
    desired = {
        3: [1, 1],
        4: [0, 2, 0, 2, 2, 4],
        5: ([1, 1, 3] if case % 2 == 0 else [3, 1, 1]),
    }
    assert labels.tolist() == desired[N]
    # Every level is in its proposed spectral band with the prescribed spin.
    for j, (e, s) in enumerate(zip(centers, labels)):
        assert -50 * S < e < cut - S // 10000000
        v = V[:, j]
        residual = times(shifted(H, int(e)), v)
        assert np.max(abs(residual)) < 10**6
        assert int(((abs(residual) + 1) ** 2).sum()) * 10**20 < S**2
        m = N % 2
        spinres = R.T @ (R @ v) - ((s * (s + 2) - m * (m + 2)) // 4) * v
        assert np.max(abs(spinres)) < 10**7
        assert int((spinres**2).sum()) * 10**12 < S**2
    assert min(np.diff(centers)) >= 0
    assert all(
        int(centers[j + 1]) - int(centers[j]) > 160000
        for j in range(k - 1)
        if labels[j] != labels[j + 1]
    )
    assert N != 4 or centers[1] - centers[0] > 101 * S // 1000
    if N == 4:
        d = operators(4)[0].astype(np.int64)
        sq = V[:, 0].astype(object) ** 2
        obs = [int(a @ sq) * S // int(sq.sum()) for a in (4 + d[0], d[1] - d[0])]
    else:
        obs = []
    return list(map(int, centers)), obs, cut, counts, err


def validate(case, t):
    from sympy import Matrix, Rational

    d, u, tpp, up, v, tpd, h = [int(Decimal(x) * S) for x in rows[case].split()]
    assert -541 * S // 1000 <= d and 1000 * d + 390 * u <= 2579 * S
    assert (
        563099 * S <= 100000 * u <= 670993 * S
        and 0 <= up <= 5 * S
        and 0 <= v <= 3 * S // 2
    )
    assert 100 * tpp == 68 * S
    assert 1000 * tpd == 1335 * S and 1000 * h == 126 * S
    for n, (e, obs, cut, cnt, res) in zip((3, 4, 5), t):
        print(
            "case",
            case,
            "N",
            n,
            "cut",
            cut / S,
            "counts",
            cnt,
            "inverse residual %.6g" % res,
        )
        print("  centers x 1e14", *e)
    e3, e4, e5 = [row[0] for row in t]
    A = (
        Matrix(
            [
                [16, -32, 8, 13],
                [16, -16, 8, -7],
                [16, 0, -24, -3],
                [16, 0, -8, 1],
                [16, 0, -8, 1],
                [16, 16, 8, 1],
            ]
        )
        / 16
    )
    fit = (A.T * A).inv() * A.T
    filt = 590 * Matrix([[0, 4, -12, -1], [0, 4, -8, 0]]) * fit
    assert 2 * filt[0, :] == Matrix([[-2065, -3540, 5605, 1475, 1475, -2950]])
    assert filt[1, :] == Matrix([[-590, -1770, 1770, 590, 590, -590]])
    assert all(sum(map(abs, filt[i, :])) < 10000 for i in range(2))
    e = Matrix(e4) / S
    pole = filt * e
    assert max(abs(pole[0] - 292), abs(pole[1] - 314)) < Rational(99901, 10000000)
    diff = e - A * fit * e
    assert diff.dot(diff) < 6 * Rational(499, 10**6) ** 2
    C = 1000 * (e3[0] + e5[0] - 2 * e4[0])
    gap = 1000 * (e5[2 if case % 2 == 0 else 1] - e5[0])
    assert 1000 * (int(t[2][2]) - e5[0]) > 6 * S
    assert abs(C - 2400 * S) < 999999 * S // 100000 and gap > 5500008 * S // 1000000
    O, Dcu = t[1][1]
    print(
        "  pole centers (meV)",
        *[round(float(x), 9) for x in pole],
        "C",
        C / S,
        "absD",
        gap / S,
        "parent obs x 1e14",
        O,
        Dcu,
    )
    return O, Dcu


def corner(arg):
    i, u, up, v, F = arg
    d = -541 * S // 1000 if i == 0 else 2579 * S // 1000 - 39 * u // 100
    p = np.array(
        [d, u, 68 * S // 100, up, v, 1335 * S // 1000, 126 * S // 1000], np.int64
    )
    H, K, R = build(p, 4)
    bound = (
        -451 * S // 100
        + 608 * (d + u - 6 * S) // 1000
        + 227 * (v - 3 * S // 4) // 1000
        - 4 * (d + u)
    )
    assert (d + u) % 1000 == 0 and v % 1000 == 0
    cut = bound + 8 * S // 10
    M = shifted(H, bound)
    W = F.T.astype(object) @ times(M, F * D).astype(object)
    assert (
        inertia(-(W + W.T) - 172800 * D * np.eye(6, dtype=np.int64).astype(object)) == 0
    )
    counts, err = count(H, K, kinetic(p), 4, cut, 0, F)
    return p[[0, 1, 3, 4]], bound, cut, counts, err


def checkparent():
    from itertools import product

    p0 = np.array([0, 6, 0.68, 2.5, 0.75, 1.335, 0.126])
    F = np.rint(spec(4, p0)[3][:, :6] * D).astype(np.int64)
    assert int(F.min()) >= -D and int(F.max()) <= D
    assert norminf(F.T @ F - S * np.eye(6, dtype=np.int64)) < S // 1000
    with Pool(8) as pool:
        for p, bound, cut, counts, err in pool.imap(
            corner,
            product(
                [0, 1],
                [563099 * S // 100000, 670993 * S // 100000],
                [0, 5 * S],
                [0, 3 * S // 2],
                [F],
            ),
        ):
            print("corner", p / S, bound / S, cut / S, counts, err, flush=True)


def transformed(u, w, h, j):
    return np.array(
        [
            8 * S // 100 - w // 5 - 96 * u // 100 + h,
            6 * S + u,
            68 * S // 100,
            w,
            18 * S // 100 + 13 * w // 100 - 33 * u // 100 + j,
            1335 * S // 1000,
            126 * S // 1000,
        ],
        np.int64,
    )


def odd(arg):
    N, u, w, h, j, F = arg
    p = transformed(u, w, h, j)
    H, K, R = build(p, N)
    coeff = {
        3: [-41075, -174, -988, 6383, 1251],
        5: [-32903, -435, -858, 13379, 11525],
    }[N]
    cut = sum(x * (v // 10000) for x, v in zip(coeff, (S, u, w, h, j))) - N * (
        int(p[0]) + int(p[1])
    )
    bound = cut - 3 * S // 100
    M = shifted(H, bound)
    W = F.T.astype(object) @ times(M, F * D).astype(object)
    assert (
        inertia(
            -(W + W.T) - 403200 * D * np.eye(W.shape[0], dtype=np.int64).astype(object)
        )
        == 0
    ), (N, u, w, h, j)
    counts, err = count(H, K, kinetic(p), N, cut, 0, F)
    return p[[0, 1, 3, 4]], bound, cut, counts, err


def checkodd(N):
    from itertools import product

    p0 = transformed(17 * S // 100, 9 * S // 4, 0, S // 100)
    r = 2 if N == 3 else 3
    F = np.rint(spec(N, p0 / S)[3][:, :r] * D).astype(np.int64)
    assert int(F.min()) >= -D and int(F.max()) <= D
    assert norminf(F.T @ F - S * np.eye(r, dtype=np.int64)) < S // 1000
    with Pool(8) as pool:
        for p, bound, cut, counts, err in pool.imap(
            odd,
            product(
                [N],
                [-37 * S // 100, 71 * S // 100],
                [0, 5 * S],
                [-9 * S // 100, 9 * S // 100],
                [-7 * S // 100, 9 * S // 100],
                [F],
            ),
        ):
            print("corner", N, p / S, bound / S, cut / S, counts, err, flush=True)


def check_witnesses():
    with Pool(4) as pool:
        results = pool.map(work, [(k, n) for k in range(2) for n in (3, 4, 5)])
    obs = [validate(i, results[3 * i : 3 * i + 3]) for i in range(2)]
    assert abs(obs[0][0] - 76417055806435) <= 100
    assert abs(obs[1][0] - 75917450984272) <= 100
    upper = 76417055806435 - 75917450984272 + 2 * 1000000
    assert upper == 499606822163
    print("occupation difference upper bound x 1e14", upper, flush=True)


# Polynomial enclosures on four-dimensional cells
import itertools
from math import isqrt
from scipy.sparse.linalg import LinearOperator, cg


def rep(N, kind):
    f = lambda x, y: [(2 - x, y), (x, 2 - y), (y, x)][kind]
    p = [sites.index(f(*s)) for s in sites]
    sign = [1] * 16
    for i, j, s in pd:
        sign[j] = s * (sum(sites[p[i]]) - sum(sites[p[j]]))

    def signed(n):
        ls = list(combinations(range(16), n))
        dic = {s: i for i, s in enumerate(ls)}
        js = []
        ss = []
        for occ in ls:
            x = [p[i] for i in occ]
            inv = sum(a > b for a, b in combinations(x, 2))
            js.append(dic[tuple(sorted(x))])
            ss.append((-1) ** inv * np.prod([sign[i] for i in occ]))
        return csr_matrix((ss, (js, np.arange(len(ls)))), shape=(len(ls), len(ls)))

    return kron(signed((N + 1) // 2), signed(N // 2), format="csr")


# x,y and diagonal reflection signs
states = [
    (4, 1, 1, -1, 0),
    (4, -1, -1, -1, 2),
    (4, 1, 1, 1, 0),
    (4, 1, -1, 0, 2),
    (4, 1, 1, -1, 6),
    (3, 1, -1, 0, 0),
    (5, 1, -1, 0, 0),
    (5, -1, -1, -1, 3),
]


@lru_cache(None)
def block(s):
    N, x, y, d, S = states[s]
    diag, hop, A = operators(N)
    R = eye(len(diag[0]), format="csr", dtype=np.int64)
    P = R
    for k, a in enumerate([x, y, d]):
        if a:
            P = (P + a * rep(N, k) @ P).tocsr()
    P.eliminate_zeros()
    i = np.flatnonzero(P.indptr[1:] > P.indptr[:-1])
    P.sort_indices()
    j = np.unique(P.indices[P.indptr[i]])
    R = P[:, j].tocsr()
    R.data = np.sign(R.data)
    m = np.asarray(R.multiply(R).sum(0)).ravel()
    di = diag[:, j]
    hh0 = R.T @ sum(a * b for a, b in zip([680, 1335, 126], hop)) @ R
    spin = R.T @ A.T @ A @ R
    # Confirm the signed orbits and all restrictions by direct integer identities.
    from scipy.sparse import diags

    assert m.min() >= 1 and m.max() <= 8 and m.sum() <= 67200
    assert (R.T @ R - diags(m, dtype=np.int64)).nnz == 0
    for k, a in enumerate((x, y, d)):
        if a:
            assert (rep(N, k) @ R - a * R).nnz == 0
    kinetic_part = sum(a * b for a, b in zip([680, 1335, 126], hop))
    assert (kinetic_part @ R - R @ deweight(hh0, m)).nnz == 0
    assert (A.T @ (A @ R) - R @ deweight(spin, m)).nnz == 0
    for left, right in zip(diag, di):
        assert (R.multiply(left[:, None]) - R.multiply(right[None, :])).nnz == 0
    return m, di, hh0.tocsr(), spin.tocsr()


def params(c, r, fine):
    if fine:
        z = np.array(
            [[-0.96, -0.20, 1, 0], [1, 0, 0, 0], [0, 1, 0, 0], [-0.33, 0.13, 0, 1]]
        )
        return np.array([0.08, 6, 0, 0.18]) + z @ c, z * r
    z = np.eye(4)
    z[0, 1] = -1
    return z @ c, z * r


@lru_cache(None)
def inds(deg):
    return [
        a
        for k in range(deg + 1)
        for a in itertools.product(range(k + 1), repeat=4)
        if sum(a) == k
    ]


def plus(a, b):
    return tuple(i + j for i, j in zip(a, b))


def minus(a, b):
    return tuple(i - j for i, j in zip(a, b))


Z = (0, 0, 0, 0)
unit = inds(1)[1:]


@lru_cache(None)
def plan(k):
    I = inds(k)
    pos = dict(zip(I, range(len(I))))
    return [
        [(pos[minus(a, b)], pos[b]) for b in I[1:] if minus(a, b) in pos] for a in I
    ]


def generate(s, c, r, fine, k):
    """Propose a cubic vector by solving the differentiated eigenvalue equation."""
    m, di, T, spin = block(s)
    p, D = params(c, r, fine)
    H = T * 0.001
    H.setdiag(H.diagonal() + m * (p @ di))
    b = (D.T @ di)[::-1].copy()
    q = 1 / np.sqrt(m)
    A = H.multiply(q[:, None]).multiply(q[None, :]).tocsr()
    N, x, y, d, S = states[s]
    if s in (0, 4):
        B = spin.multiply(q[:, None]).multiply(q[None, :])
        A = A + (0.5 if s == 0 else -0.5) * (B - S * eye(len(q)))
    rng = np.random.default_rng(4)
    lam, v = eigsh(A, k=1, which="SA", v0=rng.normal(size=len(m)), tol=1e-13)
    lam = lam[0]
    v = v[:, 0]
    assert np.linalg.norm(spin @ (q * v) - S * v / q) < 1e-7, (s, c, lam)
    I = inds(k)
    w = np.zeros((len(I), len(m)))
    e = np.zeros(len(I))
    w[0] = v
    e[0] = lam
    A.setdiag(A.diagonal() - lam)

    def dot(a):
        return A @ a + v * (v @ a)

    op = LinearOperator(A.shape, matvec=dot, dtype=float)
    for i, ab in enumerate(plan(k)[1:], 1):
        t = sum(b[j - 1] * w[h] for h, j in ab if j <= 4)
        e[i] = v @ t
        rhs = sum(e[j] * w[h] for h, j in ab) - t
        z, info = cg(op, rhs, rtol=1e-10, maxiter=200)
        assert not info
        w[i] = z
    return w * q, e, H, b


P = 10**6
V = 10**11
F = 10**14
K = 3
I = inds(K)
J = inds(2 * K)


def ceil(n, d):
    return -((-n) // d)


def deweight(A, m):
    B = A.copy().tocsr()
    z = np.repeat(m, np.diff(B.indptr))
    assert B.dtype == np.int64 and np.all(B.data % z == 0)
    B.data //= z
    return B


def rowsum(A):
    return int(abs(A).sum(axis=1).max())


def mag(a):
    return max(abs(int(a.min())), abs(int(a.max())))


def apply(A, W):
    assert rowsum(A) * mag(W) < 2**63
    return (A @ W.T).T


def trial(s, c, r, fine):
    m, di, t, spin = block(s)
    N, x, y, d, sp = states[s]
    w = generate(s, c / P, r / P, fine, K)[0]
    L = deweight(spin, m)
    # Exact polynomial in the spin Casimir.
    specvals = {3: [0, 3], 4: [0, 2, 6], 5: [0, 3, 8]}[N]
    den = int(np.prod([sp - a for a in specvals if a != sp]))
    W = np.rint(w * (V / den)).astype(np.int64)
    assert mag(W) <= V
    for a in specvals:
        if a != sp:
            op = L - a * eye(len(m), dtype=np.int64, format="csr")
            W = apply(op, W)
    assert mag(W) <= V and np.array_equal(apply(L, W), sp * W)
    if fine:
        z = np.array(
            [[-96, -20, 100, 0], [100, 0, 0, 0], [0, 100, 0, 0], [-33, 13, 0, 100]]
        )
        assert np.all(c % 100 == 0) and np.all(r % 100 == 0)
        p = np.array([80000, 6 * P, 0, 180000]) + z @ (c // 100)
        D0 = z * (r // 100)
    else:
        z = np.eye(4, dtype=np.int64)
        z[0, 1] = -1
        p = z @ c
        D0 = z * r
    A = deweight(t, m) * 1000
    A.setdiag(A.diagonal() + p @ di)
    HW = [apply(A, W)]
    for b in (D0.T @ di)[::-1]:
        assert mag(b) * V < 2**63
        HW.append(b * W)
    return m, di, W, HW


def digits(a, count):
    for i in range(count):
        yield a % P if i < count - 1 else a
        a = a // P


def gram(A, B):
    # A @ B.T by signed limbs
    assert A.shape[1] <= 67200 and mag(A) < P**2 and mag(B) < 8 * P**3
    a = np.vstack(list(digits(A, 2)))
    b = np.vstack(list(digits(B, 3)))
    assert mag(a) <= P and mag(b) <= 8 * P
    t = (a @ b.T.copy()).reshape(2, len(A), 3, len(B)).astype(object)
    return sum(t[i, :, j, :] * P ** (i + j) for i in range(2) for j in range(3))


@lru_cache(None)
def product_index(z):
    return [plus(plus(a, b), z) for a in I for b in I]


def moment(A, Ws):
    h = {}
    for z, y in zip(inds(1), Ws):
        for l, t in zip(product_index(z), gram(A, y).flat):
            h[l] = h.get(l, 0) + t
    return h


@lru_cache(None)
def jshift(a):
    return [plus(a, l) for l in J]


def divide(h, g, gmin, den):
    # p/F approximates h/(den*g)
    dct = {a: z * F for a, z in h.items()}
    gg = [g[a] * den for a in J]
    p = {}
    for a in J:
        v = (dct.pop(a, 0) + gg[0] // 2) // gg[0]
        p[a] = v
        # discard at most 1/2 unit at each eliminated coefficient
        for l, z in zip(jshift(a)[1:], gg[1:]):
            dct[l] = dct.get(l, 0) - v * z
    return p, ceil(sum(map(abs, dct.values())) + len(J) * gg[0], gmin * den)


def normup(x, m):
    # bound ||x||_m, splitting large and small entries
    if mag(x) == 0:
        return 0
    step = 1 + mag(x) // 10**7
    assert mag(x) + step < 2**63
    y = (abs(x) + step - 1) // step
    assert int(m.sum()) <= 67200 and int(y.max()) <= 10**7
    return (isqrt(int((y * y) @ m)) + 1) * step


def residual(m, W, HW, p):
    # Scale by P*V, using a degree K polynomial shift.
    R = np.zeros((len(J), len(m)), np.int64)
    idx = {a: i for i, a in enumerate(J)}

    def add(z, X):
        i = [idx[plus(z, b)] for b in I]
        assert mag(X) + mag(R[i]) < 2**63
        R[i] += X

    for a, X in zip(inds(1), HW):
        add(a, X)
    for a in I:
        sh = (p[a] + 4999) // 10000  # scale 10^10
        hi, lo = divmod(sh + 5000, 10000)
        lo -= 5000
        assert (abs(hi) + 1) * mag(W) < 2**63
        add(a, -hi * W - (lo * W // 10000))
    # floor and shift errors per component
    assert sum(normup(x, m) for x in W) < 2 * V
    return (
        sum(normup(x, m) for x in R)
        + len(J) * 260 * len(I)
        + len(I) * ceil(P * V, 10**10) * 2
    )


def cut(s, c, r, fine):
    N = states[s][0]

    def affine(y):
        u, w, h, j = map(int, y)
        if fine:
            assert (4 * u - 20 * w) % 100 == 0 and (13 * w - 33 * u) % 100 == 0
            a = 6080000 + (4 * u - 20 * w) // 100 + h
            v = 180000 + (13 * w - 33 * u) // 100 + j
        else:
            a = u
            v = j
        if N == 4:
            return (
                (-3710 * P + 608 * (a - 6 * P) + 227 * (v - 750000)) * 10000
                - 4 * a * 10**7
            ) * 10
        coeff = {
            3: [-41075, -174, -988, 6383, 1251],
            5: [-32903, -435, -858, 13379, 11525],
        }[N]
        return (
            sum(x * y for x, y in zip(coeff, (P, u, w, h, j))) * 10000 - N * a * 10**8
        )

    g = affine(c)
    return dict(zip(inds(1), [g] + [affine(c + r * np.array(b)) - g for b in unit]))


def model(s, c, r, fine):
    """Validate a Rayleigh polynomial using a separate residual norm bound."""
    m, di, W, HW = trial(s, c, r, fine)
    g = moment(W * m, [W])
    gmin = 2 * g[Z] - sum(map(abs, g.values()))
    assert gmin * 100 > 95 * V**2 and sum(map(abs, g.values())) < 2 * V**2
    h = moment(W * m, HW)
    p, rem = divide(h, g, gmin, P)
    rho = residual(m, W, HW, p)
    C = cut(s, c, r, fine)
    gap = C[Z] - p[Z] - rem - sum(abs(v - C.get(a, 0)) for a, v in p.items() if a != Z)
    assert gap > 0, (s, c, r, gap / F)
    err = rem + ceil(F**2 * rho**2, gap * gmin * P**2)
    obs = None
    if fine and s == 0:
        o = moment(W * m, [(di[0] + 4) * W])
        po, oe = divide(o, g, gmin, 1)
        assert 100 * rho < gap * (P * V // F) and gmin * 100 > 95 * V**2
        # the exact energy differs from the Rayleigh quotient by at most variance/gap
        obs = (po, oe + ceil(5 * F**2 * rho, gap * P * V))
    assert all(type(z) is int for z in [err, rem, gmin, gap, rho, *p.values()])
    return p, err, obs


# Integer exclusion certificates

from scipy.optimize import linprog

from collections import Counter

ZP = np.zeros(len(J), object)


def vec(q):
    return np.array([q.get(a, 0) for a in J], object)


class Ball:
    """Enclose a function by a degree-six polynomial and a uniform absolute radius."""

    def __init__(self, p, e=0):
        if isinstance(p, dict):
            p = vec(p)
        if isinstance(p, int):
            x = ZP.copy()
            x[0] = p
            p = x
        self.p = p
        self.e = e

    def __add__(self, w):
        if type(w) == int:
            w = Ball(w)
        return Ball(self.p + w.p, self.e + w.e)

    __radd__ = __add__

    def __mul__(self, c):
        return Ball(self.p * c, self.e * abs(c))

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, w):
        return self + (-w)

    def __rsub__(self, w):
        return -self + w

    def upper(self):
        return self.p[0] + sum(abs(self.p[1:])) + self.e

    def raise0(self):
        v = self.p.copy()
        v[0] += self.e
        return v


@lru_cache(None)
def halves(i, sgn):
    v = []
    for k in range(7):
        ii = []
        jj = []
        aa = []
        for t, b in enumerate(J):
            if b[i] >= k:
                l = list(b)
                l[i] -= k
                ii.append(J.index(tuple(l)))
                jj.append(t)
                aa.append(comb(b[i], k) * sgn**k * (64 >> b[i]))
        v.append((ii, jj, np.array(aa, object)))
    return v


def branch(A, i, sgn):
    B = np.zeros_like(A)
    for ii, jj, aa in halves(i, sgn):
        B[:, ii] += A[:, jj] * aa
    B //= 64
    B[:, 0] += len(J)
    return B


powers = np.array(J)


def exclude(A, depth=0):
    # A is a list of polynomials constrained to be nonnegative.
    stats["nodes"] += 1
    b = A[:, 0]
    tail = np.sum(abs(A[:, 1:]), axis=1)
    if any(b + tail < 0):
        return True
    A = A[b < tail]
    if not len(A):
        return False
    a = A[:, :5].copy()
    a[:, 0] += np.sum(abs(A[:, 5:]), axis=1)
    # search for a nonnegative combination with negative maximum
    z = a.astype(float) / F
    scale = np.max(abs(z), axis=1) + 1.0e-10
    z /= scale[:, None]
    # simplex of rows, bound absolute values by four auxiliaries
    ans = linprog(
        np.r_[z[:, 0], np.ones(4)],
        np.block([[z[:, 1:].T, -np.eye(4)], [-z[:, 1:].T, -np.eye(4)]]),
        np.zeros(8),
        np.array([np.r_[np.ones(len(z)), np.zeros(4)]]),
        [1.0],
        method="highs",
        options={"threads": 1},
    )
    if ans.success:
        coef = np.maximum(0, ans.x[:-4]) / scale
        lam = np.array(
            [max(0, round(float(x) * 10**12 / max(coef))) for x in coef], object
        )
        assert all(type(x) is int and x >= 0 for x in lam)
        witness = lam @ a
        assert all(type(x) is int for x in witness)
        if witness[0] + sum(abs(witness[1:])) < 0:
            stats["dual"] += 1
            return True
    if depth >= 24:
        return False
    # split where the nonlinear terms are largest
    impact = (abs(A[:, 5:].astype(float)) / (F * scale[:, None])) @ powers[5:]
    i = int(np.argmax(impact.sum(0)))
    return all(exclude(branch(A, i, sgn), depth + 1) for sgn in (-1, 1))


def box_exclude(gs):
    A = np.array([g.raise0() for g in gs], object)
    assert all(type(x) is int for x in A.flat)
    return exclude(A)


def xvars(c, r):
    ans = []
    for i in range(4):
        z = ZP.copy()
        z[0] = int(c[i]) * (F // P)
        z[4 - i] = int(r[i]) * (F // P)
        ans.append(Ball(z))
    return ans


def affine_div(g, n):
    assert np.all(g.p % n == 0) and g.e == 0
    return Ball(g.p // n)


def forms(c, r, fine):
    if fine:
        u, w, h, j = xvars(c, r)
        d = 8 * F // 100 - affine_div(96 * u + 20 * w, 100) + h
        v = 18 * F // 100 + affine_div(13 * w - 33 * u, 100) + j
    else:
        a, U, w, v = xvars(c, r)
        u = U - 6 * F
        d = a - U
        h = a - 608 * F // 100 + affine_div(20 * w - 4 * u, 100)
        j = v - 18 * F // 100 - affine_div(13 * w - 33 * u, 100)
    phys = [
        u + 36901 * F // 100000,
        70993 * F // 100000 - u,
        d + 541 * F // 1000,
        2579 * F // 1000 - d - affine_div(39 * (u + 6 * F), 100),
        v,
        3 * F // 2 - v,
    ]
    outside = [h - 9 * F // 100, -h - 9 * F // 100, j - 9 * F // 100, -j - 7 * F // 100]
    return phys, outside


def filters(e):
    a, b, c, d, l, f = e
    q = -2065 * a - 3540 * b + 5605 * c + 1475 * (d + l) - 2950 * f - 584 * F
    t = -590 * a - 1770 * b + 1770 * c + 590 * (d + l) - 590 * f - 314 * F
    return [q + F // 50, F // 50 - q, t + F // 100, F // 100 - t]


def orders(e):
    # Includes the double copy of e[3] consecutively.
    for seq in itertools.permutations(range(5)):
        if any((e[j] - e[i]).upper() < 0 for i, j in zip(seq, seq[1:])):
            continue
        z = [e[i] for i in seq for _ in range(1 + (i == 3))]
        yield seq, z


stats = Counter()


def prove(c, r, fine):
    """Exclude each bad event for every possible ordering in this cell."""
    phys, outside = forms(c, r, fine)
    if any(g.upper() < 0 for g in phys):
        return True
    if not fine and all(g.upper() <= 0 for g in outside):
        return True
    models = [model(s, c, r, fine) for s in range(8 if fine else 5)]
    e = [Ball(p, x) for p, x, _ in models]
    seqs = list(orders(e[:5]))
    assert seqs
    for seq, z in seqs:
        gs = phys + filters(z) + [b - a for a, b in zip(z, z[1:])]
        if fine:
            if seq[0] != 0:
                if not box_exclude(gs):
                    return False
                continue
            o = Ball(*models[0][2])
            for i in (6, 7):
                charge = e[i] + e[5] - 2 * e[0]
                bad = 764 * F // 1000 - o if i == 6 else o - 7593 * F // 10000
                extra = [
                    e[13 - i] - e[i] - 55 * F // 10000,
                    charge - 239 * F // 100,
                    241 * F // 100 - charge,
                    bad,
                ]
                if not box_exclude(gs + extra):
                    return False
        else:
            for out in outside:
                if not box_exclude(gs + [out]):
                    return False
    return True


def job(task):

    c, r, fine = task
    stats.clear()
    flag = prove(np.array(c), np.array(r), fine)
    assert flag, (c, r, fine)
    return stats.copy()


def grid(fine):
    if fine:
        left = [-370000, 0, -90000, -70000]
        r = [135000, 625000, 90000, 80000]
        nums = [4, 4, 1, 1]
    else:
        left = [5080000, 5630000, 0, 0]
        r = [200000, 270000, 625000, 250000]
        nums = [4, 2, 4, 3]
    for idx in itertools.product(*map(range, nums)):
        c = [a + b * (2 * j + 1) for a, b, j in zip(left, r, idx)]
        yield c, r, fine


def check_cover():
    import warnings

    warnings.filterwarnings("ignore", message="Unrecognized options")
    tasks = list(grid(False)) + list(grid(True))
    assert len(tasks) == 112
    with Pool(min(16, os.cpu_count() or 1)) as pool:
        result = pool.map(job, tasks, chunksize=1)
    assert len(result) == 112
    print("All 96 parent and 16 auxiliary cells certified.", sum(result, Counter()))
    assert 563099 - 54100 >= 508000 and 257900 * 100 + 61 * 670993 <= 668000 * 100
    assert 7640 - 7593 == 47 and 499606822163 - 47 * 10**10 <= 10**11
    print("Separation in [0.0047, 0.00499606822163] holes.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check_witnesses()
    checkparent()
    checkodd(3)
    checkodd(5)
    check_cover()
