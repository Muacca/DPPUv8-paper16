"""Verify the band-isolation and convergence certificate of Appendix B.

Run from the manuscript repository with
    python -I -B script/certificate.py
NumPy and SciPy read the binary arrays. All inequalities use Python integers
or exact rational numbers. The verifier neither generates nor updates inputs.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.sparse import load_npz


DATA = Path(__file__).resolve().parents[1] / "data" / "certificate"
DIGEST = {
    "diag.npy": "08c86fb6033a1bd724eb482b031e9236b3d8671ca7dbe5a2900f62dfef4b6d00",
    "V.npz": "3dfeb7c83502b1108bf2558e021c6f752f2392a608a988826c81b479de4171c3",
    "dV.npz": "5079306b91dbc1cf7734934293d9161f23c018bbc369dc973e0e32f444efabf9",
    "seed.npz": "fc3ca5f4f67d465f7342bd4ae6f69ab2f992ffd988983d676a5e38e940cb4782",
    "weights.npz": "28096123befefbbba920402f72e501255845532a16e21b92e16dc2b2b0e3a4b3",
}
N = 28227
SCALE = 1 << 69  # Includes the division by two for symmetrization.
R = SCALE // 4
# Strict upper bounds in millionths, in order circle, minus, plus.
CAPS = {
    "uniform": (14343339, 7107002, 7852089),
    "weakened": (14323352, 7089213, 7816157),
}


def require(condition, what):
    if not condition:
        raise ValueError(what)


def scaled(x):
    num, den = x.as_integer_ratio()
    require(SCALE % den == 0, "denominator outside the specified scale")
    return num * (SCALE // den)


def read_diagonal():
    a = np.load(DATA / "diag.npy", allow_pickle=False)
    require(a.dtype == np.float64 and a.shape == (N,), "invalid diagonal")
    d = list(map(scaled, a.tolist()))
    seeds = [i for i, x in enumerate(d) if x == 0]
    j = load_npz(DATA / "seed.npz").tocoo()
    require(j.shape == (N, 160) and len(seeds) == j.nnz == 160, "seed dimension")
    require(np.all(j.data == 1), "seed coefficients")
    require(sorted(zip(j.col.tolist(), j.row.tolist())) == list(enumerate(seeds)),
            "seed coordinates")
    require(min(abs(x) for x in d if x) == SCALE // 2, "unperturbed gap")
    require(sum(x < -R for x in d) == 70 and sum(x < R for x in d) == 230,
            "counts at zero coupling")
    return d, seeds


def absolute_edges(files):
    # Sum the two orientations and all signed contributions before taking
    # absolute values. A pair represents both entries of the symmetric matrix.
    totals = {}
    for name in files:
        mat = load_npz(DATA / name).tocoo()
        require(mat.dtype == np.float64 and mat.shape == (N, N), "transition shape")
        for i, j, x in zip(mat.row.tolist(), mat.col.tolist(), mat.data.tolist()):
            v = scaled(x)
            if v == 0:
                continue
            require(i != j and v % 2 == 0, "diagonal entry or invalid scale")
            pair = (i, j) if i < j else (j, i)
            totals[pair] = totals.get(pair, 0) + v // 2
    edges = [(i, j, abs(v)) for (i, j), v in totals.items() if v]
    require(len(edges) == 171802, "edge count")
    require(10 * max(v for _, _, v in edges) > 7 * SCALE, "norm comparison")
    return edges


def parity(edges, seeds):
    adj = [[] for _ in range(N)]
    for i, j, _ in edges:
        adj[i].append(j)
        adj[j].append(i)
    signs = [0] * N
    for first in seeds + list(range(N)):
        if signs[first]:
            continue
        signs[first] = 1
        stack = [first]
        while stack:
            i = stack.pop()
            for j in adj[i]:
                if not signs[j]:
                    signs[j] = -signs[i]
                    stack.append(j)
                require(signs[i] == -signs[j], "non-bipartite transition graph")
    require(all(signs[i] == 1 for i in seeds), "inconsistent seed signs")
    require((signs.count(1), signs.count(-1)) == (11680, 16547), "parity counts")


def compare(d, edges, w, mode, cap):
    require(len(w) == N and all(type(v) is int and 0 < v <= 2**25 for v in w),
            "invalid integer weight")
    if mode == "circle":
        dist = [abs(abs(x) - R) for x in d]
        side = [True] * N
        bound = Fraction(1793, 125)
    else:
        b = -R if mode == "minus" else R
        dist = [abs(x - b) for x in d]
        side = [x > b for x in d]
        bound = Fraction(32, 3)
    require(min(dist) > 0, "unperturbed level at the boundary")
    rows = [0] * N
    for i, j, v in edges:
        if side[i] == side[j]:
            rows[i] += v * w[j]
            rows[j] += v * w[i]
    denominators = [x * y for x, y in zip(dist, w)]
    # Verify the displayed bound row by row, then report the exact maximum.
    require(all(10**6 * x < cap * y for x, y in zip(rows, denominators)), mode)
    value = max(Fraction(x, y) for x, y in zip(rows, denominators))
    require(value < Fraction(cap, 10**6) < bound, "certificate threshold")
    print(f"  {mode:6s}   {value} < {cap}/1000000 < {bound}")


def main():
    for filename, expected in DIGEST.items():
        require(sha256((DATA / filename).read_bytes()).hexdigest() == expected, filename)
    d, seeds = read_diagonal()
    with np.load(DATA / "weights.npz", allow_pickle=False) as weights:
        for name, caps in CAPS.items():
            files = ["V.npz"] if name == "uniform" else ["V.npz", "dV.npz"]
            edges = absolute_edges(files)
            parity(edges, seeds)
            print(name)
            for mode, cap in zip(("circle", "minus", "plus"), caps):
                compare(d, edges, weights[f"{name}_{mode}"].tolist(), mode, cap)
    print("Pass. Both configurations satisfy the integer inequalities and parity test.")


if __name__ == "__main__":
    main()
