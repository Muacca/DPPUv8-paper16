"""Figures 2 and 4, from generator errors and the four-mode matrix."""
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
out = root / "LaTeX" / "figures"
data = root / "data"
ink = "#173651"
mpl.rcParams.update({"font.size": 9.3, "font.family": "DejaVu Serif",
    "mathtext.fontset": "dejavuserif", "axes.spines.top": False,
    "axes.spines.right": False, "axes.labelcolor": ink, "axes.edgecolor": ink,
    "axes.titlecolor": ink, "axes.titlesize": 9.4, "axes.linewidth": .7,
    "legend.frameon": False, "legend.fontsize": 8.4, "text.color": ink,
    "xtick.color": ink, "ytick.color": ink, "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2, "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42})
styles = [("Uniform", "#007D79", "o", "-"), ("Weakened", "#B84F22", "s", "--")]
def panes(titles, bottom):
    fig, axes = plt.subplots(1, 2, figsize=(6.12, 2.64))
    fig.subplots_adjust(left=.090, right=.98, bottom=bottom, top=.855, wspace=.32)
    for ax, title in zip(axes, titles):
        ax.set_title(title, loc="left", pad=8, weight="bold")
        ax.grid(axis="y", color="#DFE6EA", lw=.6)
        ax.set_axisbelow(True)
    return fig, axes

def save(fig, name, target=out):
    fig.savefig(target / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)

def generator():
    d = np.genfromtxt(data / "generator.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    fig, (ax, bx) = panes(("(a)  Operator norm", "(b)  Quartet frequencies"), .275)
    for name, color, marker, line in styles:
        a = d[d["case"] == name]
        kw = dict(c=color, ms=5 if marker == "o" else 4, marker=marker, ls=line,
                  mfc=color if marker == "o" else "white", lw=1.3)
        ax.semilogy(a["n"], a["operator"], label=name, **kw)
        bx.semilogy(a["n"], abs(a["dc"]), **kw)
        bx.semilogy(a["n"], a["centered"], **kw)
    for x in (ax, bx):
        x.minorticks_off()
        x.set_xticks(range(2,13,2))
        x.set_xlabel(r"Order $n$")
    ax.set_yticks(10.**np.arange(-5,0))
    bx.set_yticks(10.**np.arange(-9,0,2))
    bx.text(8, .003, r"$|\delta c|$", ha="center")
    bx.text(4.5, 3.e-8, r"$\max_j|\delta\eta_j|$", ha="center")
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=2, bbox_to_anchor=(.52,-.005))
    save(fig, "generator")

def quartet(*, target=out, right=.98):
    d = json.loads((data / "quartet.json").read_text())
    fig, (ax, bx) = panes(("(a)  Difference factor", "(b)  Ideal contrast, 01 minus 26"), .275)
    fig.subplots_adjust(right=right)
    T = np.linspace(0,1200,6001)
    for x, lo in ((ax,0), (bx,900)):
        for u,v in [(921,961),(1025,1065),(1130,1170)]:
            x.axvspan(u,v,color="#E3ECF2", lw=0)
        x.set(xlim=(lo,1200),ylim=(-1.12,1.12), xlabel=r"Transport time $T$")
        x.axhline(0, color="#7B8790", lw=.7)
        x.set_xticks(np.linspace(lo,1200,4,dtype=int))
    for name, color, _, line in styles:
        a,b,k = (d[name][key] for key in ("a","b","kappa"))
        diff = np.cos((a-b)*T)
        contrast = diff*np.cos((a+b)*T)*np.cos(2*k*T)
        ax.plot(T, diff, color=color, ls=line, label=name, lw=1.6)
        bx.plot(T, contrast, color=color, ls=line, lw=1.6)
    zero = d["Weakened"]["first_zero"]
    ax.plot(zero,0,"o",ms=3.2,color=ink)
    ax.annotate(f"{zero:.2f}", (zero,0), (zero+20,.29), fontsize=8,
                arrowprops=dict(arrowstyle="-",lw=.8,color=ink))
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=2, bbox_to_anchor=(.52,-.005))
    save(fig, "quartet", target)

if __name__ == "__main__":
    out.mkdir(parents=True, exist_ok=True)
    generator()
    quartet()
