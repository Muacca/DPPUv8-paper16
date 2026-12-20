# Data for Version 1

All paths below are relative to this directory. Load numeric NumPy archives with the default pickle-free reader. Sparse files use SciPy's load_npz. The scripts resolve their inputs relative to the script location.

## Reduced basis and operators

The 28,227 rows use the reduced, zero-magnetization basis in Appendix A.2. The same row order is used throughout.

| File | Meaning |
| --- | --- |
| `certificate/diag.npy` | Diagonal of the uncoupled Hamiltonian relative to the six-occupation shell at −1.5. |
| `certificate/V.npz`, `certificate/dV.npz` | Signed uniform transition matrix and additive change for opposite-edge weakening. Symmetrize their combination before multiplying by the coupling. |
| `certificate/seed.npz` | Isometric injection of the 160 main seeds, in column order. |
| `certificate/weights.npz` | Weights for the integer bounds of Appendix B. |
| `dynamics/basis.npz` | Occupation N, occupation NA on sites 0, 3, 5, 6 and local Pauli eigenvalue sigma0 at site 0, with zero on a vacancy. |
| `dynamics/Spin.npz` | Total spin squared. |
| `dynamics/X.npy` | Four prepared columns A, Z, +, −. The matrix replay recomputes these from the uniform graph and compares up to one common overall sign. |
| `dynamics/obs01.npz`, `obs37.npz`, `obs26.npz`, `obs45.npz` | Leg readout maps. The squared output norms are the joint detection probabilities. |
| `dynamics/obsT.npz`, `dynamics/obsS.npz` | Local contraction maps on leg 26. The received operator is the adjoint of obsT times obsS. |

The matrix replay uses a spectral evaluation of the Gaussian on the isolated band. At this center the filter outside that band is below exp(−1400). The original state was obtained by Chebyshev filtering as described in Appendix A.3. The reference band at fixed coupling is solved by iteration of the invariant graph equation with a residual check. The series calculation is separate.

## Time and frequency data

- `phase_reference.csv` contains the 513 calibration samples. The angular frequency is fixed at 2.538.
- `accuracy_traces.npz` contains T, y and z. Time T runs from 0 through 1200 at spacing 1/64. The first axes are configuration (uniform, weakened), model (full, eighth order) and sample number. For y the final axis orders the four legs as 01, 37, 26, 45 in percentage points. The array z stores the complex difference between quarter turns.
- `mean_terms.npz` uses prefixes Uniform_ and Weakened_. E contains 40 singlet and then 72 triplet energies in transport units. TS and ST are complex matrices with the bra sector first. Entry (a,b) multiplies exp[i(Ea−Eb)T]. The two coefficients are kept separately. The scalar static is added once. The scalar c_ref is the mean of the four lowest triplet levels of the reference generator relative to its lowest singlet. The check computes c8 from E and rotates TS by the positive shift phase and ST by its inverse. Individual coefficients can change with basis choices inside degenerate eigenspaces. Compare signals and scores.
- `generator.csv`, `quartet.json` and `signal_figures.npz` supply the numerical figures. The [CSV guide](tables/README.md) defines the table columns and denominators.

The full detector traces, selected spectral results and plot data are inputs to the comparisons. Full eigenvector sets and microscopic state histories are outside the archive.
