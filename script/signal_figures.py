"""Recreate five vector figures from the numerical plot data.

Run python -I -B script/signal_figures.py [output_directory]
from the manuscript repository. The default output is LaTeX/figures.

The arrays are numerical extracts. The case axis is Uniform, Weakened.
* windows contains the boundaries of three transport intervals.
  leg_means is indexed by case, model (full, eighth), interval and leg
  (01, 37, 26, 45). Each mean uses midpoint samples, in percentage points.
  T and quadrature give the weakened case in the last interval, both
  models on the full time grid including endpoints.
* errors is indexed by case, comparison (as displayed) and metric
  (maximum leg RMS in percentage points, complex RMS).
* fft_omega is the union of both displayed frequency windows in ascending
  order. fft_amplitude stores absolute, coherent-gain-normalized residual
  amplitudes by case, dimension (160, 164) and frequency bin. Each
  modulus is divided by the sum of the periodic Hann window samples.
* scaling_lower and scaling_upper are indexed by case, coupling and
  column (n = 64t, gap, transport frequency, fractional mismatch).
* edges and weights use graph order O6, O8, C8. Columns of weights are
  lower branch, upper branch and all frequencies, in absolute units.
"""
import hashlib
from io import BytesIO
from pathlib import Path
import sys

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Patch
from matplotlib.ticker import NullFormatter, NullLocator

PAPER = Path(__file__).resolve().parents[1]
DATA = PAPER / "data" / "signal_figures.npz"
DIGEST = "63e0a5cb4ab96b9ee4f16ed7ae230213b805808b0d05e2f08615e4bd4a2e50b4"
NAVY, TEAL, ORANGE = "#173651", "#008675", "#BF5226"
GRAY, FAINT = "#536877", "#d6e0e5"
CONFIGS = ("Uniform", "Weakened")
WIDTH = 6.0
mpl.rcParams.update({
    "font.family": "DejaVu Serif", "font.size": 8.4, "axes.labelsize": 8.6,
    "mathtext.fontset": "stix", "pdf.fonttype": 42, "axes.axisbelow": True,
    "axes.edgecolor": "#98acb9", "axes.linewidth": .6, "axes.labelcolor": NAVY,
    "text.color": NAVY, "xtick.color": NAVY, "ytick.color": NAVY,
    "axes.spines.right": False, "axes.spines.top": False,
    "xtick.labelsize": 7.6, "ytick.labelsize": 7.6, "xtick.major.size": 0,
    "ytick.major.size": 0, "xtick.major.pad": 4, "ytick.major.pad": 3,
    "legend.fontsize": 8, "legend.frameon": False, "grid.color": FAINT,
    "grid.linewidth": .55, "lines.linewidth": 1.35, "path.simplify": False,
    "axes.formatter.useoffset": False,
})


def save(fig, dest, name):
    path = dest / (name + ".pdf")
    buffer = BytesIO()
    fig.savefig(buffer, format="pdf", bbox_inches="tight", pad_inches=.055,
                metadata={"Creator": "Matplotlib", "CreationDate": None, "ModDate": None})
    plt.close(fig)
    content = buffer.getvalue()
    if not path.exists() or path.read_bytes() != content:
        path.write_bytes(content)
    print(path.name, hashlib.sha256(content).hexdigest())


def title(ax, text):
    ax.set_title(text, loc="left", fontsize=9, weight="bold", pad=6, color=NAVY)


def legend(fig, items, y, n=None):
    fig.legend(handles=items, loc="center", bbox_to_anchor=(.525, y),
               ncol=n or len(items), handlelength=2.0, handletextpad=.5,
               columnspacing=1.55, borderaxespad=0, borderpad=0)


def signal(data, dest):
    legs = ["01", "37", "26", "45"]
    windows = data["windows"]
    fig = plt.figure(figsize=(WIDTH, 3.82))
    colors = NAVY, TEAL
    legend(fig, [Line2D([], [], color=c, marker="s", markersize=5, ls=ls, label=text)
                 for c, ls, text in zip(colors, ("-", "--"), ("Full Hamiltonian", "Eighth order"))], .989)
    for col, caption in enumerate(CONFIGS):
        ax = fig.add_axes([.095+.472*col, .605, .421, .265])
        title(ax, f"({'ab'[col]}) {caption}")
        centers = np.arange(3)*4.8 + 1.5
        x = ((centers-1.5)[:, None]+np.arange(4)).ravel()
        for idx, values in enumerate(data["leg_means"][col]):
            ax.bar(x+(idx-.5)*.41, values.ravel(), width=.39, color=colors[idx], lw=0)
        for xc, (lo,hi) in zip(centers, windows):
            ax.text(xc,-.245,f"{lo}–{hi}",ha="center",va="top",
                    transform=ax.get_xaxis_transform(),fontsize=7.7)
        for xc in (3.9,8.7):
            ax.axvline(xc, lw=.7, color=FAINT)
        ax.grid(axis="y")
        ax.set(xlim=(-.6,13.2), ylim=(0,56), yticks=[0, 25, 50])
        ax.set_xticks(x, legs*3, fontsize=7.0)
        if not col:
            ax.set_ylabel(r"Mean $y_e$ (pp)")
    ax = fig.add_axes([.095, .114, .893, .26])
    title(ax, "(c) Weakened, final window")
    for idx, quad in enumerate(data["quadrature"]):
        ax.plot(data["T"], quad, color=colors[idx], ls=("-", "--")[idx])
    ax.grid(axis="y")
    ax.set(xlim=(1130,1170), xticks=np.arange(1130,1171,5), ylim=(-.46,.085),
           yticks=[-.4,-.2,0], xlabel=r"Transport time $T$", ylabel="Quadrature")
    save(fig, dest, "signal")


def errors(data, dest):
    labels = ["Eighth order", r"$H^{(8)}\to K$", r"$F_2\to F$", "Omit static term"]
    colors = [NAVY, ORANGE]
    fig = plt.figure(figsize=(WIDTH, 2.18))
    legend(fig, [Patch(color=c, label=label) for c, label in zip(colors, CONFIGS)], .994)
    for j in range(2):
        ax = fig.add_axes([.203+.414*j, .11, .368, .68])
        title(ax, ["(a) Maximum leg RMS (pp)", "(b) Complex RMS"][j])
        limit = [.221, .036][j]
        ax.grid(axis="x")
        for i, vals in enumerate(data["errors"][:, :, j]):
            for k, val in enumerate(vals):
                y = k + (i-.5)*.37
                ax.barh(y, val, height=.316, color=colors[i], lw=0)
                ax.text(val+limit*.022, y, f"{val:.{4+j}f}", va="center", fontsize=7.15)
        ax.set_xlim(0,limit)
        ax.set_xticks([[0,.05,.1,.15,.2], [0,.01,.02,.03]][j])
        ax.set_ylim(3.5,-.5)
        ax.set_yticks(np.arange(4), labels if j==0 else [""]*4, fontsize=8.1)
        for y in [.5,1.5,2.5]:
            ax.axhline(y,lw=.5,color=FAINT)
    save(fig, dest, "errors")


def fft(data, dest):
    fig, axes = plt.subplots(2,2,figsize=(WIDTH, 2.34),sharey=True,sharex="col")
    fig.subplots_adjust(left=.14,right=.979,top=.851,bottom=.224,hspace=.18,wspace=.157)
    freq = data["fft_omega"]
    for i, label in enumerate(CONFIGS):
        for j, amp in enumerate(data["fft_amplitude"][i]):
            for col, center in enumerate((-124.25,-133.5)):
                ax = axes[i,col]
                sel = abs(freq-center)<=.15
                ax.plot(freq[sel],amp[sel]*1e4, color=[NAVY,ORANGE][j],
                        marker=[".","o"][j],ls=["-","none"][j],ms=[2,3][j],mfc="none",mew=.75)
                ax.set(xlim=(center-.155,center+.155),ylim=(-.85,10.6),yticks=[0,5,10])
                ax.set_xticks([[-124.4,-124.3,-124.2,-124.1],[-133.6,-133.5,-133.4]][col])
                ax.grid(axis="y")
        axes[i,0].set_ylabel(label,rotation=0,ha="right",va="center",labelpad=7,fontsize=8.1)
    fig.text(-.017,.952,r"Residual amplitude ($\times 10^{-4}$)",ha="left",va="center",fontsize=8.6)
    fig.legend(handles=[Line2D([],[],color=NAVY,lw=1.3,label="160 states"),
                Line2D([],[],color=ORANGE,ls="none",marker="o",mfc="none",ms=4,label="164 states")],
               loc="center right",bbox_to_anchor=(.989,.952),ncol=2,handletextpad=.5,columnspacing=1.55)
    fig.text(.52,.033,r"Angular frequency $\omega$ in transport time",ha="center",fontsize=8.6)
    save(fig, dest, "fft")


def scaling(data, dest):
    fig, axs = plt.subplots(1,3,figsize=(WIDTH,2.38))
    fig.subplots_adjust(left=.078, right=.982, top=.77,bottom=.245, wspace=.405)
    titles = [r"(a) Gap $g_\pm$", r"(b) Frequency $\Omega_\pm$", "(c) Mismatch (%)"]
    for ax, label in zip(axs, titles):
        title(ax, label)
        ax.grid(axis="y")
    axs[0].axhline(.5,ls=":",color=GRAY,lw=1)
    axs[1].set_xscale("log")
    axs[1].set_yscale("log")
    axs[2].set_yscale("log")
    n = np.linspace(1.9,6.2,50)
    axs[1].plot(n,.5/(n/64)**2,ls=":",color=GRAY,lw=1.2,zorder=2.5)
    for i, key in enumerate(("scaling_lower", "scaling_upper")):
        for k, rows in enumerate(data[key]):
            n, g, omega, mismatch = rows.T
            t = n/64
            col = (TEAL,ORANGE)[i]
            options = dict(marker=["o","s"][k],ms=[5.7,3.1][k],mec=col,
                           mfc=["white",col][k],color=col,mew=1.0,ls=["-","--"][k],lw=.84)
            axs[0].plot(t*t*1000,g,**options)
            # The two branches almost coincide at weak coupling. Use open
            # outlines to keep both visible at the same coordinates.
            axs[1].plot(n,omega,**dict(options,marker=""))
            axs[1].plot(n,omega,**dict(options,ls="none",mfc="none" if not k else col,zorder=3))
            axs[2].plot(n,100*mismatch,**dict(options,ls="none",ms=[5.3,3.6][k]))
    axs[0].set(xticks=[0,2,4,6,8],xlim=(-.05,9.45),ylim=(.465,.526),
               yticks=[.47,.48,.49,.50,.51,.52],xlabel=r"$10^3\,t^2$")
    axs[1].set(xlim=(1.83,6.65),ylim=(38,675))
    axs[1].set_yticks([50,100,200,500], ["50","100","200","500"])
    axs[2].set(xlim=(1.6,6.4),ylim=(.000006,.055))
    axs[2].set_yticks([1e-5,1e-4,1e-3,1e-2])
    for ax in axs[1:]:
        ax.set_xticks(np.arange(2,7),list("23456"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel(r"$n=64t$")
    legend(fig, [Line2D([],[],color=TEAL,label="Lower"),
                 Line2D([],[],color=ORANGE,label="Upper"),
                 Line2D([],[],color=NAVY,ls="none",marker="o",ms=5,mfc="white",label="Uniform"),
                 Line2D([],[],color=NAVY,ls="none",marker="s",ms=4,label="Weakened"),
                 Line2D([],[],color=GRAY,ls=":",label=r"$1/(2t^2)$")],.99)
    save(fig, dest, "scaling")


def weights(data, dest):
    names = ("O6","O8","C8")
    fig = plt.figure(figsize=(WIDTH,3.31))
    ax = fig.add_axes([.102,.083,.886,.468])
    ax.set_yscale("log")
    ax.set(xlim=(-.5,2.5),ylim=(5e-10,1.25),ylabel="Spectral weight")
    ax.set_xticks([0,1,2],names)
    ax.set_yticks([1e-8,1e-6,1e-4,1e-2,1])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.grid(axis="y")
    points = {'0':(1,1),'1':(1,0),'3':(2,0),'2':(3,0),'4':(0,1),'5':(0,0),'7':(2,1),'6':(3,1)}
    for i, graph in enumerate(names):
        edges = data["edges"][i].split()
        xcenter = .102 + .886*(i+.5)/3
        g = fig.add_axes([xcenter-.124,.676,.248,.318])
        g.set_aspect("equal")
        g.set_xlim((.17,3.83) if graph=="O6" else (-.33,3.33))
        g.set_ylim(-.86,1.34)
        g.axis("off")
        vertices = sorted(set("".join(edges)))
        for e in edges:
            u,v = (points[node] for node in e)
            arc = "arc3,rad=-.4" if e=="25" else "arc3"
            g.add_patch(FancyArrowPatch(u,v,connectionstyle=arc,arrowstyle="-",
                        color=ORANGE if e=="26" else GRAY,lw=2.1 if e=="26" else 1.15))
        for v in vertices:
            col = TEAL if v=="0" else ORANGE if v in "26" else NAVY
            g.add_patch(Circle(points[v],.23,edgecolor=col,lw=1,facecolor=col if v in "026" else "white"))
            g.text(*points[v],v,va="center",ha="center",color="white" if v in "026" else NAVY,fontsize=7.4)
        g.text(2 if graph=="O6" else 1.5,-.883,graph,ha="center",va="center",weight="bold")
        ax.axvline(i, color=FAINT, lw=.55)
    series = [(-.12, TEAL, "o", r"Lower $W_{\rm low}$"),
              (.12, ORANGE, "s", r"Upper $W_{\rm up}$"),
              (0, NAVY, "D", r"All frequencies $W$")]
    for vals, (offset, col, marker, label) in zip(data["weights"].T, series):
        ax.plot(np.arange(3)+offset,vals,ls="none",marker=marker,mfc=col,mec="white",mew=.5,
                ms=6.6,label=label)
    legend(fig,ax.get_legend_handles_labels()[0],.621)
    save(fig, dest, "weights")


def main(dest):
    raw = DATA.read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("The figure data differ from the manuscript archive.")
    dest.mkdir(parents=True, exist_ok=True)
    with np.load(BytesIO(raw), allow_pickle=False) as archived:
        data = dict(archived)
    for plot in (signal, errors, fft, scaling, weights):
        plot(data, dest)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("Usage  python script/signal_figures.py [output_directory]")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else PAPER / "LaTeX" / "figures")
