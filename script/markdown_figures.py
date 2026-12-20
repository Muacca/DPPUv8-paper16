"""Render the ten figures in the Japanese Markdown edition at 225 dpi."""

import argparse
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile


FIGURES = Path(__file__).resolve().parents[1] / "LaTeX" / "figures"
SOURCES = (
    "figures/network.tex", "generator.pdf", "signal.pdf", "quartet.pdf",
    "errors.pdf", "fft.pdf", "scaling.pdf", "weights.pdf",
    "appendices/orders.tex", "appendices/controls.tex",
)


def schematic_pdf(source, work):
    text = source.read_text(encoding="utf-8")
    begin, end = r"\begin{tikzpicture}", r"\end{tikzpicture}"
    picture = text[text.index(begin):text.index(end) + len(end)]
    preamble = r"""\documentclass[11pt,border=4pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,tikz}
\usetikzlibrary{arrows.meta,positioning,calc}
\begin{document}"""
    (work / source.name).write_text(
        "\n".join((preamble, picture, r"\end{document}")), encoding="utf-8"
    )
    result = subprocess.run(
        ["pdflatex", "-halt-on-error", "-interaction=nonstopmode", source.name],
        cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )
    if result.returncode:
        raise RuntimeError(result.stdout.decode("utf8", "replace")[-1500:])
    return work / source.with_suffix(".pdf").name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new or empty directory")
    parser.add_argument("--plots", type=Path, default=FIGURES, help="numerical PDF directory, except Figure 4")
    args = parser.parse_args()
    if args.output.exists() and (not args.output.is_dir() or any(args.output.iterdir())):
        parser.error("choose a new or empty output directory")

    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        for number, name in enumerate(SOURCES, start=1):
            if name == "quartet.pdf":
                # Keep the final tick at 1200 clear of the PNG boundary.
                draw = runpy.run_path(str(Path(__file__).with_name("band_figures.py")))["quartet"]
                draw(target=work, right=.968)
                pdf = work / name
            elif name.endswith(".tex"):
                pdf = schematic_pdf(FIGURES.parent / name, work)
            else:
                pdf = args.plots / name
            prefix = work / f"fig{number:02}"
            subprocess.run(["pdftoppm", "-r", "225", "-png", "-singlefile", pdf, prefix], check=True)

        args.output.mkdir(parents=True, exist_ok=True)
        for png in sorted(work.glob("fig*.png")):
            with png.open("rb") as source, (args.output / png.name).open("xb") as target:
                shutil.copyfileobj(source, target)
    print(f"Rendered ten figures in {args.output}")


if __name__ == "__main__":
    main()
