"""Replay the uniform phase calibration of Section 3 and Appendix A.

Run python -I -B script/check_axis.py from the manuscript repository.
The CSV holds the original 513 calibration samples of the complex receiver
difference, with the singlet amplitude times the conjugate triplet amplitude.
The long traces and all effective Hamiltonians are excluded from this step.
"""
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parents[1] / "data" / "phase_reference.csv"
OMEGA = 2.538
OFFSET = 1.2535605874100928


def main():
    with DATA.open(encoding="ascii") as stream:
        if stream.readline().strip() != "T,real_z,imag_z":
            raise ValueError("Unexpected detector columns")
        samples = np.loadtxt(stream, delimiter=",")
    if samples.shape != (513, 3) or not np.isfinite(samples).all():
        raise ValueError("Expected 513 finite calibration samples")
    time, real, imag = samples.T
    if not np.array_equal(time, np.linspace(36, 72, 513)):
        raise ValueError("Unexpected calibration grid")
    mean = np.mean((real + 1j * imag) * np.exp(-1j * OMEGA * time))
    phase = np.angle(mean)
    np.testing.assert_allclose(phase, OFFSET, rtol=0, atol=1e-13)
    print(f"Uniform phase offset = {phase:.16f} rad")
    print(f"Absolute difference from the manuscript = {abs(phase - OFFSET):.3g} rad")


if __name__ == "__main__":
    main()
