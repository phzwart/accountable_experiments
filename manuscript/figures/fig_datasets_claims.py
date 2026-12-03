"""
Figure 3: the three datasets and what their claims accept and reject.
Each row is one dataset: the map of the quantity the claims speak to, a site whose prediction the claim
accepts, and one it rejects (black: measured truth; orange dashed: prediction from the coarser levels;
grey: the natural neighbours that enter it; blue band: the tolerance).

    python manuscript/figures/fig_datasets_claims.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

FIG = Path(__file__).resolve().parent
sys.path.insert(0, str(FIG))
import fig_claims as FC  # noqa: E402
import fig_datasets as FD  # noqa: E402

INK, INK2 = FD.INK, FD.INK2


def main():
    fig, axs = plt.subplots(3, 3, figsize=(7.2, 7.4), facecolor="white",
                            gridspec_kw=dict(hspace=0.62, wspace=0.72, left=0.07, right=0.95, top=0.91,
                                             bottom=0.07, width_ratios=[1.05, 1, 1]))

    def bar(im, ax, label):
        cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
        cb.set_label(label, fontsize=6.5)
        cb.ax.tick_params(labelsize=6)

    # IR
    img, _ = FD.ir_amide()
    ax = axs[0, 0]
    # rotated 90° clockwise to fill the panel: y runs to the right, x runs downwards
    im = ax.imshow(img.T, origin="upper", cmap="viridis",
                   extent=(-0.5, img.shape[0] - 0.5, img.shape[1] - 0.5, -0.5),
                   vmin=0, vmax=np.nanpercentile(img, 99.5))
    ax.set_xlabel("y (µm)"); ax.set_ylabel("x (µm)")
    ax.set_title("(a) IR map: amide I", loc="left", fontsize=8)
    bar(im, ax, "absorbance")
    FC.ir_panels(axs[0, 1:])

    # NaCl
    _, pres, (xs, ys), _, h = FD.nacl_fwhm()
    ext = (xs[0], xs[-1], ys[0], ys[-1])
    ax = axs[1, 0]
    ax.imshow(np.where(pres, np.nan, 0.0), origin="lower", cmap="Greys", vmin=-1, vmax=3, extent=ext)
    im = ax.imshow(h, origin="lower", cmap="Blues", extent=ext,
                   norm=LogNorm(vmin=np.nanpercentile(h, 2), vmax=np.nanpercentile(h, 99.5)))
    ax.set_xlabel("stage x (mm)"); ax.set_ylabel("stage y (mm)")
    ax.set_title("(d) NaCl scan: (200) line height", loc="left", fontsize=8)
    bar(im, ax, "counts")
    FC.nacl_panels(axs[1, 1:])

    # synthetic
    _, img, _, X, Y = FD.saxs_map()
    ax = axs[2, 0]
    ax.imshow(np.where(np.isnan(img) & (X + Y <= 1), 0.0, np.nan), origin="lower", cmap="Greys", vmin=-1, vmax=3,
              extent=(0, 1, 0, 1))
    im = ax.imshow(img, origin="lower", cmap="plasma", extent=(0, 1, 0, 1))
    lab = FD.SF.classify(X, Y).astype(float)
    lab[lab < 0] = np.nan
    ax.contour(X, Y, lab, levels=[0.5, 1.5, 2.5], colors="white", linewidths=0.6)
    ax.plot([0, 1], [1, 0], color=INK2, lw=0.8)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xlabel("oil fraction x"); ax.set_ylabel("surfactant fraction y")
    ax.set_title("(g) Synthetic map: dominant peak", loc="left", fontsize=8)  # phases; the claim is on the profile
    bar(im, ax, "q* (Å$^{-1}$)")
    FC.saxs_panels(axs[2, 1:])

    # panel titles: verdict plus the number the claim tests, read from the helper titles
    import re
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    letters = {(0, 1): "b", (0, 2): "c", (1, 1): "e", (1, 2): "f", (2, 1): "h", (2, 2): "i"}
    for (r, c), L in letters.items():
        ax = axs[r, c]
        old = ax.get_title(loc="left")
        verdict = "accepted" if c == 1 else "rejected"
        m = re.search(r"mean ρ = ([0-9.]+)", old)
        d = re.search(r"ΔFWHM = ([0-9.]+)", old)
        if m:
            stat = f"mean deviation {m.group(1)} " + ("≤ 1" if c == 1 else "> 1")
        else:
            stat = f"width off by {d.group(1)} " + ("≤" if c == 1 else ">") + " 0.02 nm$^{-1}$"
        ax.set_title(f"({L}) {verdict}\n{stat}", loc="left", fontsize=7.5)
        ax.tick_params(labelsize=6.5)
        ax.xaxis.label.set_size(7); ax.yaxis.label.set_size(7)
        if c == 2:
            ax.set_ylabel("")
    axs[2, 1].set_ylabel("deviation (envelopes)")
    for ax in (axs[2, 1], axs[2, 2]):
        ins = ax.child_axes[0] if ax.child_axes else None
        if ins is not None:
            ins.set_title("measured, log–log", fontsize=5.5, pad=1.5, color=INK2)
    for r in range(3):
        axs[r, 0].tick_params(labelsize=6.5)
        axs[r, 0].xaxis.label.set_size(7); axs[r, 0].yaxis.label.set_size(7)
    leg = axs[0, 1].get_legend()
    if leg is not None:
        leg.remove()
    handles = [Line2D([], [], color=FC.INK, lw=1.2, label="measured (truth)"),
               Line2D([], [], color=FC.ORANGE, lw=1.2, ls="--", label="predicted"),
               Line2D([], [], color=FC.GRID, lw=1.6, label="neighbours (width ∝ weight)"),
               Patch(color=FC.BLUE, alpha=0.25, lw=0, label="tolerance"),
               Line2D([], [], color=FC.INK, lw=2.4, label="width at half max. (NaCl)")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.665, 0.995), ncol=3, frameon=False,
               fontsize=6.3, handlelength=2.2, columnspacing=1.2)
    fig.savefig(FIG / "fig_datasets_claims.png", dpi=200)
    fig.savefig(FIG / "fig_datasets_claims.pdf")
    print("wrote", FIG / "fig_datasets_claims.png")


if __name__ == "__main__":
    main()
