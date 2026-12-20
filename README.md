# Triplet transport and singlet–triplet interference on a finite quaternion gauge–rotor network

Muacca · DPPUv8 Paper 16 · Version 1 · First release: 2026-12-20

A local spin rotation is followed by either uniform evolution or weakening of two opposite edges of the inner cycle. The paper asks whether an effective Hamiltonian for a single band can account for both the change of the leading leg and the complex signal at the opposite end.

[日本語本文・目次](README_ja.md) · [References](REFERENCES.md)

## Reading the article

- [Article with Appendices A–F](DPPUv8-paper16.pdf). Appendices A–C give the microscopic conventions, convergence proof and mode analysis. Appendices D–F cover order selection, the prospective comparison, control experiments and numerical checks.
- [LaTeX source](LaTeX/main.tex) and [appendices](LaTeX/appendices/).
- [Numerical tables and column conventions](data/tables/README.md), [matrix and signal data](data/README.md) and [change log](CHANGELOG.md).

The eighth-order comparison uses the two configurations on which that order was selected. The inputs were prepared with the full Hamiltonian. The interband analysis uses full eigenpairs and includes its own tests of visibility in the original signal.

## Building the article

The vector figures are included. Compilation was tested with pdfLaTeX from TeX Live 2025. From the root of this directory, run the following commands to compile the article and resolve cross-references.

```text
cd LaTeX
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
cd ..
```

The output is `LaTeX/main.pdf`. The copy at the top level is named `DPPUv8-paper16.pdf`.

## Checking the results

Tested with Python 3.12.10, NumPy 2.3.5, SciPy 1.16.3 and Matplotlib 3.10.7. Install the [tested dependencies](requirements.txt) in a Python environment with `python -m pip install -r requirements.txt` if needed. The following commands use relative paths from this directory and read only the files included here.

```text
python -I -B script/check_axis.py
python -I -B script/check_accuracy.py
python -I -B script/check_mean.py
python -I -B script/certificate.py
python -I -B script/recompute.py
```

- The first program computes the phase reference from the original 513 early measurements in `data/phase_reference.csv`. The calibration grid includes times between the samples of the long traces.
- The second uses `data/accuracy_traces.npz` to rescore the full and eighth-order waveforms on both grids. It checks Table 1, the response maxima, the unchanged uniform control and the phase contribution. The array axes are documented in the script.
- `check_mean.py` reconstructs the two spin directions of the complex signal separately, keeps the static term fixed and reproduces all four rows of the mean-frequency diagnostic on page 30. It uses the supplied mean of the reference band. Table 1 uses the original eighth-order predictions.
- `certificate.py` checks the integer inequalities in Appendix B using `data/certificate/`. The two matrices are constructed by exact symmetrization of the stored values. The analytic argument from the inequalities to the convergence bound is part of the paper. Appendix C.4 uses a separate spin-compatible parity of the ideal rotor Hamiltonian.
- `recompute.py` starts with the reduced matrices. It rebuilds the uniform filtered state, rotates all four inputs, solves for the invariant band of each configuration, and calculates the even orders from two through ten with the same second-order map. It checks the order comparison and transfer controls in Table 5 and Section 5.3. It propagates both the original and shifted eighth-order generators at all 76,801 times. It verifies the archived effective signals, the unchanged leg responses and the scores in [mean_shift.csv](data/tables/mean_shift.csv). The optional argument `--export NEW_DIRECTORY` writes fresh copies of the two diagnostic files in a new directory.

To regenerate the numerical figures in `LaTeX/figures/`, run

```text
python -I -B script/band_figures.py
python -I -B script/signal_figures.py
```

The first program draws Figures 2 and 4 from `data/generator.csv` and `data/quartet.json`. The second draws Figures 3 and 5–8, including the residual spectra in Figure 6 from `data/signal_figures.npz`. The remaining diagrams are included in the TeX sources.

To render all ten figures for the Japanese Markdown edition, run `python -I -B script/markdown_figures.py --output figures_ja_new` with pdfLaTeX and Poppler's `pdftoppm` installed. Choose an empty or new output directory. The supplied copies are in [LaTeX/figures/ja/](LaTeX/figures/ja/).

The microscopic detector histories and selected interband spectral results are supplied as comparison data. The programs do not repeat the full long-time microscopic propagation or all spin-resolved diagonalizations. Appendices A and F describe the calculations and the scope of verification.
