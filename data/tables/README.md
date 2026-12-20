# Numerical tables for Version 1

These CSV files contain numerical summaries. The mean-frequency table retains floating-point values from the matrix replay. Other tables use rounded exports. The export checked the archived inputs, rescored the saved time traces for the order comparison on both grids, and checked the reported extension ratios and selected-bin discrepancies. It did not rerun the microscopic evolution or recompute the eigenpairs. The displayed precision allows comparisons across tables. It does not certify the last digits.

## Reading the rows

- `Uniform` uses equal edges. `Weakened` reduces the couplings on edges 13 and 25 to 0.975 after the source operation. Unless a coupling is specified, `t = 1/16`.
- With `T = k/64`, `odd` is the main sample and `even` is a check on the same evolution. RMS errors use `720 < T < 1200`. Window means use the three closed intervals listed in `windows.csv`.
- `leg_rms_pp` is the largest RMS error among the four legs. `pooled_pp` gives all legs equal weight before taking the square root. `complex_rms` uses the modulus of the complex difference. `leg_window_pp` and `axis_window` are maxima of absolute signed mean errors over windows and legs or fixed-axis components. The four limits are 3 pp for both leg errors and 0.10 for both complex errors.
- `_pp` means percentage points, `_pct` means percent and `_rad` means radians. Other ratios and shares are fractions. Frequencies use transport time unless labeled microscopic. Signed errors are approximate minus reference.

## Transport and phase

| File | Contents |
| --- | --- |
| [accuracy.csv](accuracy.csv) | Table 1. Eighth order, odd grid, full evolution as reference. |
| [mean_shift.csv](mean_shift.csv) | Section 7.1 and Appendix F.2. The reference quartet mean replaces the eighth-order mean by adding `shift = c_ref - c8` to every spin-one energy. The before and after columns give complex RMS, maximum axis window error and maximum leg RMS. `mse_drop_pct` is 100 times one minus the squared RMS ratio. This diagnostic uses information from the full band. |
| [windows.csv](windows.csv) | Window means for the full and eighth-order signals. The parallel and perpendicular components use the common phase axis. The modulus is averaged before any phase comparison. |
| [orders.csv](orders.csv) | Appendix D, Table 5 and additional controls. H2 through H10 retain the same second-order map and frozen residual. H6_shift changes the mean to the eighth-order value. Ritz4 and Ritz5 compress the microscopic Hamiltonian with maps built through orders four and five. |
| [transfer.csv](transfer.csv) | The target is always the weakened full evolution. The model uses either the changed couplings or the unchanged uniform prediction. The sixth-order rows come from the earlier prospective test. The eighth-order comparison uses the known configurations. |
| [substitutions.csv](substitutions.csv) | Section 7. K and F are the reference generator and isometry. Numbered H and F denote truncation orders. The angle is the largest principal angle to the reference band. Frozen and omitted columns vary the treatment of the complement. The last two columns give maximum leg RMS when only the projected lower quartet or only the remaining complement is frozen. |
| [coupling.csv](coupling.csv) | Mean and centered frequency errors for five couplings. Order twelve was checked only at the level of the generator and spectrum. |

In the order and coupling tables, `c` averages the four triplet frequencies measured from the singlet. `max_abs_delta_eta` measures the largest error after centering each quartet. `phase_share` gives the phase term's share of complex mean-square error. `leading` lists the three leading legs in time order. `passes_four` concerns the four absolute waveform tolerances alone.

## Extension and spectral comparisons

| File | Contents |
| --- | --- |
| [extensions.csv](extensions.csv) | Table 2 uses the odd rows of Reference and Eighth. Reference omits the residual before and after adding the quartet. Eighth includes a frozen residual and orthogonalizes the map on extension. Reference_frozen adds the frozen term on both sides. Eighth_aligned uses the orthogonalized map on both sides. |
| [line_controls.csv](line_controls.csv) | Post-comparison substitutions in the four lower lines of the eighth-order extension. The denominator remains the original eighth-order cluster power. |
| [visibility.csv](visibility.csv) | Section 9. Selected center bins of the continuous Hann transform. The positive mean gap is `g`, with `Omega = g/t²`. The signed bin frequency is `omega_bin`. The discrepancy is `100 * abs(branch - full) / abs(full)` in percent, using both complex coefficients at that bin. |
| [weights.csv](weights.csv) | Table 3 uses grouping width 1e-10 and a coefficient cutoff of 1e-16 for C8. The open graphs O6 and O8 use no cutoff, marked by an empty field. Other rows test sensitivity. |

In the extension table the reductions compare late RMS errors. The remaining percentages compare residual power after and before extension at `|omega| > 12` and in `[-124.40, -124.10]`. Power uses all 76,800 samples with `0 <= T < 1200` and a periodic Hann window on both grids.

For the graph comparison, `W` is the full squared coefficient norm. `W_minus` restricts this to microscopic frequencies in `[-0.60, -0.40]`, giving `negative_share = W_minus / W`. The lower and upper weights use the same interval. Residual percentages compare coefficient norms after subtracting the indicated families within common frequency groups. The ratio `upper_over_lower` compares squared norms.
