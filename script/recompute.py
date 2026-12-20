"""Matrix replay for the common preparation, Tables 1 and 5 and the mean test in Appendix F.2.

The microscopic readout is a supplied comparison target. The two generator
calculations, rotations, static terms and effective signals are rebuilt here.
"""
import os
for var in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"
import argparse
import csv
from pathlib import Path
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

DATA = Path(__file__).resolve().parents[1] / "data"
CERT, DYN = DATA/"certificate", DATA/"dynamics"
t = 1/16
CASES = ("Uniform", "Weakened")


def peak(x):
    return float(np.max(np.abs(x)))


def polar(Y):
    a, q = la.eigh(Y.T @ Y)
    assert a.min() > .99
    F = Y @ ((q / np.sqrt(a)) @ q.T)
    assert peak(F.T @ F - np.eye(F.shape[1])) < 1.e-10
    return F


def inverse(d, idx):
    inv = np.divide(-1., d, out=np.zeros_like(d), where=abs(d) > 1.e-10)
    assert np.count_nonzero(inv == 0) == len(idx) and not inv[idx].any()
    return inv[:, None]


def series(d, W, idx, order):
    """Intermediate normalization. Include t^k in each coefficient."""
    inv = inverse(d, idx)
    J = np.zeros((len(d), len(idx)))
    J[idx] = np.eye(len(idx))
    X = [J]
    B, S, A, stages = {}, {}, {}, {}
    H = 0.
    for k in range(1, order+1):
        tmp = W @ X[-1]
        b = tmp[idx]
        if k % 2:
            assert peak(b) < 1.e-11
        else:
            B[k] = b
            # S is the positive square root of the Gram series.
            if k > 2:
                n = k-2
                G = sum(X[i].T @ X[n-i] for i in range(1, n))
                S[n] = (G - sum(S[i] @ S[n-i] for i in range(2, n, 2))) / 2
            A[k] = b + sum(S[i]@B[k-i] - A[k-i]@S[i] for i in range(2, k, 2))
            assert peak(A[k] - A[k].T)/t**2 < 1.e-9
            H = H + A[k]/t**2
            stages[k] = (H + H.T)/2
        if k < order:
            for i in range(2, k, 2):
                tmp -= X[k-i] @ B[i]
            X.append(inv * tmp)
    return stages, polar(sum(X[:3]))


def band(d, W, idx):
    """Solve the graph equation at fixed coupling without truncating in t."""
    inv = inverse(d, idx)
    Y = np.zeros((len(d), len(idx)))
    Y[idx] = I = np.eye(len(idx))
    for it in range(1, 241):
        B = W @ Y
        B -= Y @ B[idx]
        B *= inv
        B[idx] = I
        change = peak(B-Y)
        Y = B
        if change < 2.e-15:
            break
    else:
        raise ArithmeticError("Invariant graph iteration")
    F = polar(Y)
    HF = (d[:, None]*F + W@F)/t**2
    K = F.T @ HF
    K = (K+K.T)/2
    err = peak(HF - F@K)
    assert err < 1.e-9 and peak(la.eigvalsh(K))*t**2 < .25
    assert la.eigvalsh(F[idx]).min() > 0
    print(f"  Invariant graph in {it} steps, max residual {err:.3g}")
    return K, F


def sectors(spin, idx):
    s, Q = la.eigh(spin[idx][:, idx].toarray())
    return [Q[:, abs(s-j) < 1.e-9] for j in (0, 2)]


def levels(H, blocks):
    energies, vectors = [], []
    for q in blocks:
        a, u = la.eigh(q.T @ H @ q)
        U = q @ u
        assert peak(H@U - U*a) < 1.e-9
        energies.append(a)
        vectors.append(U)
    E = np.concatenate(energies)
    return E, np.column_stack(vectors), E[40:44].mean()-E[0]


def prepare(d, W, N, sigma, spin, H4, q0, K, F):
    low = np.flatnonzero(abs(d+.5) < 1.e-10)
    assert len(low) == 70
    q = sectors(spin, low)[0]
    lower = series(d+.5, W, low, 4)[0][4]
    a, u = la.eigh(q.T @ lower @ q)
    center = .5 + t**2 * (la.eigvalsh(q0.T @ H4 @ q0)[0] - a[0])
    assert abs(center-.49290479307674295) < 1.e-12
    v0 = np.zeros_like(d)
    v0[low] = q @ u[:, 0]
    H = sp.diags(d) + W
    eg, g = eigsh(H, which="SA", k=1, v0=v0, tol=1.e-14)
    eg, g = eg[0], g[:, 0]
    assert abs(eg-1.5+2.031254378721039) < 1.e-12 and peak(H@g-eg*g) < 1.e-11
    a = W.tocoo()
    use = N[a.row] == N[a.col]-2
    C = sp.csr_matrix((-a.data[use]/(8*t), (a.row[use], a.col[use])), shape=W.shape)
    # Evaluate the Gaussian spectrally. Outside the isolated band its operator
    # norm is at most exp(-1400), using the real-axis gap in Appendix B.
    assert .5*(256*(.25-abs(eg+center)))**2 > 1400 and abs(eg+center) < .25
    e, u = la.eigh(K)
    weight = np.exp(-.5*(256*(t*t*e - eg - center))**2)
    chi = F @ (u @ (weight * (u.T @ (F.T @ (C@g)))))
    prob = chi @ chi
    assert abs(prob-.0237275261) < 5.e-11
    X = (chi/np.sqrt(prob))[:, None] * np.exp(-.5j*np.outer(sigma, [0, np.pi, np.pi/2, -np.pi/2]))
    ref = np.load(DYN/"X.npy")
    if np.vdot(ref[:, 0], X[:, 0]).real < 0:
        X *= -1
    assert peak(X-ref) < 1.e-9
    print(f"  Filter center {center:.14f}, success {prob:.12f}, max input difference {peak(X-ref):.3g}")
    return X


def propagate(H, blocks, F2, X, obs, T):
    E, U, c = levels(H, blocks)
    L = F2 @ U
    b = L.T @ X
    R = X - L @ b
    assert peak(F2.T @ R) < 1.e-9

    def operators(A):
        P = [o @ A for o in obs]
        return [p.conj().T @ p for p in P[:4]] + [P[5].conj().T @ P[4]]

    kernels, static = [], []
    for k, (M, D) in enumerate(zip(operators(L), operators(R))):
        i, j, g = (1, 0, 100) if k < 4 else (2, 3, 1)
        def coeff(m):
            return np.outer(b[:, m].conj(), b[:, m])
        kernels.append(g * M * (coeff(i)-coeff(j)))
        static.append(g * (D[i, i]-D[j, j]))
    out = np.empty((len(T), 5), complex)
    for start in range(0, len(T), 2048):
        sl = slice(start, start+2048)
        v = np.exp(-1j*np.outer(T[sl], E-E[0]))
        for j, A in enumerate(kernels):
            out[sl, j] = np.sum(v.conj() * (v @ A.T), axis=1) + static[j]
    assert peak(out[:, :4].imag) < 1.e-8
    terms = dict(E=E, TS=kernels[4][40:, :40], ST=kernels[4][:40, 40:], static=static[4])
    return out[:, :4].real, out[:, 4], terms, c


def score(T, signals, ref, parity):
    y, z = signals
    mask = (np.arange(len(T)) % 2 == parity)
    late = mask & (720 < T) & (T < 1200)
    e = z - ref[1]
    frame = e * np.exp(-1j*(2.538*T + 1.2535605874100928))
    m = np.array([frame[mask & (a <= T) & (T <= a+40)].mean() for a in (921, 1025, 1130)])
    diff = y - ref[0]
    win = [mask & (a <= T) & (T <= a+40) for a in (921, 1025, 1130)]
    legs = ("01", "37", "26", "45")
    leaders = " ".join(legs[np.argmax(y[w].mean(axis=0))] for w in win)
    return dict(complex_rms=np.sqrt(np.mean(abs(e[late])**2)), axis_window=max(peak(m.real), peak(m.imag)),
                leg_rms_pp=np.sqrt(np.mean(diff[late]**2, axis=0)).max(),
                leg_window_pp=max(peak(diff[w].mean(axis=0)) for w in win),
                pooled_pp=np.sqrt(np.mean(diff[late]**2)), leading=leaders)


def order_scan(stages, blocks, F2, X, obs, T, y, z, i):
    """Change only the generator. Include the unchanged uniform controls."""
    with (DATA/"tables/orders.csv").open(encoding="utf8") as f:
        orders = list(csv.DictReader(f))
    with (DATA/"tables/transfer.csv").open(encoding="utf8") as f:
        transfer = list(csv.DictReader(f))
    eight = None
    for order, h in stages.items():
        ans = propagate(h, blocks, F2, X, obs, T)
        if order == 8:
            eight = ans
        for parity, grid in ((1, "odd"), (0, "even")):
            r, = [r for r in orders if (r["case"], r["grid"], r["model"]) ==
                  (CASES[i], grid, f"H{order}")]
            scores = score(T, ans[:2], (y[i, 0], z[i, 0]), parity)
            leaders = scores.pop("leading")
            assert leaders == r["leading"] == ("01 26 01", "26 01 26")[i]
            assert abs(float(r["c"])-ans[3]) < 1.e-10
            passed = (max(scores["leg_rms_pp"], scores["leg_window_pp"]) <= 3 and
                      max(scores["complex_rms"], scores["axis_window"]) <= .10)
            assert str(passed) == r["passes_four"] and passed == (order in (8, 10))
            for k, v in scores.items():
                assert abs(float(r[k])-v) < 1.e-7, (order, grid, k)
            if order in (6, 8):
                control, = [r for r in transfer if (r["model_case"], r["grid"], int(r["order"])) ==
                            (CASES[i], grid, order)]
                compare = score(T, ans[:2], (y[1, 0], z[1, 0]), parity)
                for k in scores:
                    assert abs(float(control[k])-compare[k]) < 1.e-7, (order, grid, k)
    assert eight is not None and sorted(stages) == [2, 4, 6, 8, 10]
    print("  Orders 2 through 10, controls and leaders verified on both grids. Passing orders 8 and 10.")
    return eight


def main(export):
    assert __debug__
    d = np.load(CERT/"diag.npy")
    spin = sp.load_npz(DYN/"Spin.npz").tocsr()
    J = sp.load_npz(CERT/"seed.npz").toarray()
    idx = J.argmax(axis=0)
    assert np.array_equal(J[idx], np.eye(160)) and np.count_nonzero(J) == 160
    with np.load(DYN/"basis.npz") as f:
        N, NA, sigma = f["N"], f["NA"], f["sigma0"]
    sign = (-1)**(NA+1)
    assert np.array_equal(N, 2*spin.diagonal()) and sum(sign > 0) == 11648
    assert np.all(sign[idx] == 1) and np.all(sign[abs(d+.5) < 1.e-10] == -1)
    a, b = spin.nonzero()
    assert np.all(NA[a] == NA[b])
    blocks = sectors(spin, idx)
    assert [q.shape[1] for q in blocks] == [40, 72]
    P = blocks[1] @ blocks[1].T
    obs = [sp.load_npz(DYN/f"obs{e}.npz") for e in ("01", "37", "26", "45", "S", "T")]
    with np.load(DATA/"accuracy_traces.npz") as f:
        T, y, z = f["T"], f["y"], f["z"]
    rows, bundle = [], {}
    V = sp.load_npz(CERT/"V.npz")
    for i, case in enumerate(CASES):
        print(case, flush=True)
        if i:
            V = V + sp.load_npz(CERT/"dV.npz")
        W = (V+V.T)*(t/2)
        a, b = W.nonzero()
        assert np.all(sign[a] == -sign[b])
        stages, F2 = series(d, W, idx, 10)
        K, F = band(d, W, idx)
        if i == 0:
            X = prepare(d, W, N, sigma, spin, stages[4], blocks[0], K, F)
        cref = levels(K, blocks)[2]
        y0, z0, terms, c8 = order_scan(stages, blocks, F2, X, obs, T, y, z, i)
        dy, dz = peak(y0-y[i, 1]), peak(z0-z[i, 1])
        assert dy < 1.e-7 and dz < 1.e-8
        delta = cref - c8
        y1, z1, _, c1 = propagate(stages[8]+delta*P, blocks, F2, X, obs, T)
        assert peak(y1-y0) < 1.e-7 and abs(c1-cref) < 1.e-11
        print(f"  Max original discrepancies {dy:.3g} pp, {dz:.3g} complex")
        print(f"  Mean shift {delta:+.11g}, max leg change {peak(y1-y0):.3g} pp")
        terms["c_ref"] = cref
        bundle.update({case+"_"+k: v for k, v in terms.items()})
        for parity, grid in ((1, "odd"), (0, "even")):
            ref = (y[i, 0], z[i, 0])
            def three_signals(u, v):
                result = score(T, (u, v), ref, parity)
                return result["complex_rms"], result["axis_window"], result["leg_rms_pp"]
            r0, a0, l0 = three_signals(y0, z0)
            r1, a1, l1 = three_signals(y1, z1)
            rows.append(dict(case=case, grid=grid, c8=c8, c_ref=cref, shift=delta,
                             complex_before=r0, complex_after=r1, axis_before=a0, axis_after=a1,
                             mse_drop_pct=100*(1-(r1/r0)**2), leg_before_pp=l0, leg_after_pp=l1))
            print(f"  {grid}: complex {r0:.8f} -> {r1:.8f}, window {a0:.8f} -> {a1:.8f}")
    if export:
        export.mkdir(parents=True, exist_ok=False)
        np.savez_compressed(export/"mean_terms.npz", **bundle)
        with (export/"mean_shift.csv").open("w", newline="", encoding="utf8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    else:
        with (DATA/"tables/mean_shift.csv").open(encoding="utf8") as f:
            saved = list(csv.DictReader(f))
        assert len(rows) == len(saved)
        for r, s in zip(rows, saved):
            for k, v in r.items():
                if isinstance(v, str):
                    assert v == s[k]
                else:
                    assert abs(v-float(s[k])) < (1.e-5 if k == "mse_drop_pct" else 1.e-8), k
    print("Matrix replay passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="write the two diagnostic files to a new directory")
    main(parser.parse_args().export)
