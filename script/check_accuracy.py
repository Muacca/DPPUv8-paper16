"""Recompute the transport and phase scores from sampled detector signals.

Run python -I -B script/check_accuracy.py in the manuscript repository.
This NumPy replay starts at the two detector readouts. It uses the fixed
phase reference in the paper and requires no propagation or phase fit.

In data/accuracy_traces.npz, T[k] = k/64 for k = 0,...,76800.
y[case, model, k, leg] is the real response in percentage points.
z[case, model, k] is the complex receiver signal. Cases are uniform and
weakened. Models are full and eighth order. Legs are 01, 37, 26 and 45.
The archive preserves float64 and complex128 values losslessly.
"""
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parents[1] / "data" / "accuracy_traces.npz"
DIGEST = "4ea6dc5a30d3c0727241b1752bb35dca0d1b6cf224b68c402e490e324d2c2fcc"
CASES = ("Uniform", "Weakened")
LEGS = np.array(["01", "37", "26", "45"])
WINDOWS = ((921, 961), (1025, 1065), (1130, 1170))
LEADERS = (("01", "26", "01"), ("26", "01", "26"))
LIMITS = np.array([3.0, 3.0, 0.10, 0.10])
# Table 1 uses the odd grid. The last entry of the weakened row changes
# by one in the last decimal on the interleaved grid.
TABLE = (("0.1310", "0.1858", "0.02546", "0.04283"),
         ("0.1589", "0.1824", "0.02396", "0.03578"))


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def rounded(values, expected, label):
    """Check each value at exactly the number of decimal places quoted."""
    require(len(values) == len(expected), label + " count mismatch")
    places = [len(s.partition(".")[2]) for s in expected]
    actual = tuple(f"{v:.{n}f}" for v, n in zip(values, places))
    require(actual == expected, f"{label} gave {actual}, expected {expected}")


def read_traces():
    raw = DATA.read_bytes()
    require(sha256(raw).hexdigest() == DIGEST, "Detector archive checksum mismatch")
    with np.load(BytesIO(raw), allow_pickle=False) as data:
        T, y, z = data["T"], data["y"], data["z"]
    require(np.array_equal(T, np.arange(76801) / 64), "Unexpected time grid")
    require(y.shape == (2, 2, T.size, 4) and z.shape == (2, 2, T.size),
            "Unexpected detector axes")
    require((T.dtype, y.dtype, z.dtype) == (np.float64, np.float64, np.complex128),
            "Unexpected precision")
    require(np.isfinite(y).all() and np.isfinite(z).all(), "Nonfinite detector reading")
    return T, y, z


def rms(x, axis=None):
    return np.sqrt(np.mean(np.abs(x)**2, axis=axis))


def phase_percent(v, z):
    """Phase contribution to the total squared error, including signal nodes."""
    amplitude = (abs(v) - abs(z))**2
    phase = 2 * (abs(v) * abs(z) - (v * z.conj()).real)
    total = abs(v - z)**2
    np.testing.assert_allclose(amplitude + phase, total, atol=2e-15, rtol=1e-12)
    return 100 * phase.mean() / total.mean()


def check_case(i, odd, y, z, frame, late, windows):
    name = CASES[i]
    y_full, y_eighth = y[i]
    z_full, z_eighth = z[i]
    dy = y_eighth - y_full
    dz = z_eighth - z_full

    def means(x):
        return np.array([x[w].mean(axis=0) for w in windows])

    # The signed means precede both the absolute value and the maximum.
    axis_error = means(dz * frame)
    scores = np.array([rms(dy[late], axis=0).max(),
                       np.max(abs(means(dy))),
                       rms(dz[late]),
                       max(abs(axis_error.real).max(), abs(axis_error.imag).max())])
    require(np.all(scores <= LIMITS), name + " exceeds an accuracy limit")
    expected = TABLE[i]
    if not odd and i == 1:
        expected = expected[:3] + ("0.03577",)
    rounded(scores, expected, name + " accuracy")

    phase = phase_percent(z_eighth[late], z_full[late])
    phase_expected = ("96.48", "98.43")[i]
    rounded([phase], (phase_expected,), name + " phase share")
    print(f"{name:10s}  {scores[0]:.6f}  {scores[1]:.6f}  "
          f"{scores[2]:.7f}  {scores[3]:.7f}  {phase:.5f}%")

    full, eighth = means(y_full), means(y_eighth)
    for label, values in (("Full", full), ("Eighth", eighth)):
        leaders = tuple(LEGS[values.argmax(axis=1)])
        require(leaders == LEADERS[i], f"Unexpected leaders for {name} {label}")
        print(f"  {label:6s}  leaders {' '.join(leaders)}    "
              f"mean y_26 (pp) {'  '.join(f'{v:.3f}' for v in values[:, 2])}")
    if odd:
        receiver = (("2.252", "52.042", "1.316"), ("32.983", "1.724", "40.224"))
        rounded(full[:, 2], receiver[i], name + " receiver")
        middle_expected = ("51.867", "1.699")[i]
        rounded([eighth[1, 2]], (middle_expected,), name + " middle window")

    if i == 1:
        # Compare both predictions with exactly the same weakened reference.
        held_y = rms((y[0, 1] - y_full)[late])
        held_z = rms((z[0, 1] - z_full)[late])
        pooled = rms(dy[late])
        require(pooled < held_y and scores[2] < held_z, "Held prediction control")
        print(f"  Pooled leg RMS (pp) and complex RMS, held     {held_y:.6f}  {held_z:.7f}")
        print(f"  Pooled leg RMS (pp) and complex RMS, updated  {pooled:.6f}  {scores[2]:.7f}")
        rounded([held_y, held_z, pooled, scores[2]],
                ("23.94", "0.5024", "0.1030", "0.0240"), "Control")
        if odd:
            require(full[0, 1] > 20, "First-window side leg 37")
            magnitude = [means(abs(s))[-1] for s in z[i]]
            perpendicular = [means(s * frame)[-1].imag for s in z[i]]
            rounded(magnitude, ("0.54104", "0.54055"), "Final modulus")
            rounded(perpendicular, ("-0.19881", "-0.23459"), "Final quadrature")
            print(f"  Final mean modulus, full and eighth          {magnitude[0]:.5f}  {magnitude[1]:.5f}")
            print(f"  Final perpendicular component                {perpendicular[0]:.5f}  "
                  f"{perpendicular[1]:.5f}")


def main():
    T, y, z = read_traces()
    frame = np.exp(-1j * (2.538 * T + 1.2535605874100928))
    for odd, label in ((True, "Odd (primary)"), (False, "Even")):
        sample = np.arange(T.size) % 2 == int(odd)
        late = sample & (720 < T) & (T < 1200)
        windows = [sample & (lo <= T) & (T <= hi) for lo, hi in WINDOWS]
        require(late.sum() == (15360 if odd else 15359), "Late sample count")
        require(all(w.sum() == (1280 if odd else 1281) for w in windows),
                "Window sample count")
        print(f"\n{label} grid, {late.sum()} late samples, {windows[0].sum()} per window")
        print("Case        Leg RMS   Leg win.  Complex    Axis win.  Phase share")
        for i in range(len(CASES)):
            check_case(i, odd, y, z, frame, late, windows)
    print("\nBoth grids pass all accuracy, phase and control checks.")


if __name__ == "__main__":
    main()
