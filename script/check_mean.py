"""Replay the two spin directions of the retrospective mean test, Appendix F.2."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import csv
from pathlib import Path
import numpy as np

DATA = Path(__file__).resolve().parents[1]/"data"
EXPECTED = [("0.025458", "0.006769", "0.042834", "0.000258"),
            ("0.025458", "0.006770", "0.042832", "0.000260"),
            ("0.023964", "0.004247", "0.035779", "0.000504"),
            ("0.023963", "0.004247", "0.035773", "0.000507")]


def reconstruct(T, terms, name):
    E, TS, ST, static, ref = [terms[name+"_"+k] for k in ("E", "TS", "ST", "static", "c_ref")]
    assert E.shape == (112,) and TS.shape == (72, 40) and ST.shape == (40, 72)
    mean = E[40:44].mean() - E[0]
    positive, negative = np.empty((2, T.size), dtype=complex)
    for a in range(0, len(T), 1024):
        k = slice(a, a+1024)
        vs = np.exp(-1j*np.outer(T[k], E[:40]))
        vt = np.exp(-1j*np.outer(T[k], E[40:]))
        positive[k] = np.sum((vt.conj()@TS)*vs, axis=1)
        negative[k] = np.sum((vs.conj()@ST)*vt, axis=1)
    # A triplet on the bra gains +delta*T. The reverse coefficient is separate.
    phase = np.exp(1j*(ref-mean)*T)
    return mean, float(ref), positive+negative+static, positive*phase+negative*phase.conj()+static


def main():
    with (DATA/"tables/mean_shift.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 4
    with np.load(DATA/"accuracy_traces.npz") as f:
        T, y, z = f["T"], f["y"], f["z"]
    assert np.array_equal(T, np.arange(76801)/64)
    axis = np.exp(-1j*(2.538*T + 1.2535605874100928))
    for i, case in enumerate(("Uniform", "Weakened")):
        with np.load(DATA/"mean_terms.npz") as terms:
            c8, ref, base, shifted = reconstruct(T, terms, case)
        baseline = np.max(abs(base-z[i, 1]))
        assert baseline < 1.e-8
        print(f"{case}, shift {ref-c8:+.8g}, max difference from original {baseline:.3g}")
        for j, grid in enumerate(("odd", "even")):
            row = rows[2*i+j]
            assert (row["case"], row["grid"]) == (case, grid)
            choose = np.arange(T.size) % 2 == 1-j
            late = choose & (T > 720) & (T < 1200)
            assert late.sum() == 15360-j
            errors = np.column_stack((base, shifted)) - z[i, 0, :, None]
            mse = np.mean(abs(errors[late])**2, axis=0)
            rotated = errors * axis[:, None]
            win = np.array([rotated[choose & (lo <= T) & (T <= lo+40)].mean(axis=0)
                            for lo in (921, 1025, 1130)])
            values = [*np.sqrt(mse), *np.maximum(abs(win.real), abs(win.imag)).max(axis=0)]
            assert tuple(f"{v:.6f}" for v in values) == EXPECTED[2*i+j]
            decrease = 100*(1-mse[1]/mse[0])
            if j == 0:
                assert round(decrease, 2) == (92.93, 96.86)[i]
            leg = np.sqrt(((y[i, 1, late]-y[i, 0, late])**2).mean(axis=0)).max()
            for key, val in zip(("c8", "c_ref", "shift", "complex_before", "complex_after",
                                 "axis_before", "axis_after", "mse_drop_pct", "leg_before_pp",
                                 "leg_after_pp"), (c8, ref, ref-c8, *values, decrease, leg, leg)):
                assert abs(val-float(row[key])) < (1.e-5 if key == "mse_drop_pct" else 1.e-8), key
            print(f"  {grid:4s} RMS {values[0]:.6f} -> {values[1]:.6f}, "
                  f"axis {values[2]:.6f} -> {values[3]:.6f}, MSE decrease {decrease:.2f}%")
    print("Appendix F.2 passed on both grids.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
