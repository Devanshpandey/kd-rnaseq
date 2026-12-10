#!/usr/bin/env python3
"""Render figures from the result tables in results/. Reads tables only; runs anywhere.
Usage: python3 scripts/08_figures.py   (from the repo root)"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R, OUT = "results", "results/figures"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "sans-serif", "pdf.fonttype": 42})
ARM = {"CTRL": "#7a7a7a", "ANGPTL3": "#0072B2", "PCSK9": "#E69F00", "DOUBLE": "#009E73"}
ARM_LABEL = {"CTRL": "Scramble control", "ANGPTL3": "ANGPTL3 siRNA", "PCSK9": "PCSK9 siRNA",
             "DOUBLE": "Double siRNA"}


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight")
    plt.close(fig)


# 1. PCA
pca = pd.read_csv(f"{R}/de/pca.csv")
fig, ax = plt.subplots(figsize=(4.2, 3.6))
for g in ARM:
    d = pca[pca.group == g]
    ax.scatter(d.PC1, d.PC2, s=45, color=ARM[g], label=ARM_LABEL[g], edgecolor="white", lw=0.6)
ax.set_xlabel(f"PC1 ({100 * pca.pve1[0]:.0f}% of variance)")
ax.set_ylabel(f"PC2 ({100 * pca.pve2[0]:.0f}% of variance)")
ax.set_title("Samples separate by siRNA arm", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
save(fig, "fig1_pca")

# 2. Knockdown gate
kd = pd.read_csv(f"{R}/de/knockdown_check.csv")
kd["label"] = kd.target + "\nin " + kd.contrast.str.replace("_vs_CTRL", "").str.replace(
    "DOUBLE", "double").map(lambda a: a if a == "double" else "single") + " arm"
fig, ax = plt.subplots(figsize=(5.4, 3.4))
cols = ["#0072B2" if p else "#D55E00" for p in kd["pass"]]
ax.bar(kd.label, kd.pct_remaining, color=cols, width=0.6)
ax.axhline(50, color="black", lw=0.8, ls="--")
ax.text(-0.45, 51.5, "gate: at most 50% remaining", ha="left", fontsize=8)
for i, v in enumerate(kd.pct_remaining):
    ax.text(i, v + 1.5, f"{v:.0f}%", ha="center", fontsize=8)
ax.set_ylabel("Target mRNA remaining (% of control)")
ax.set_ylim(0, 100)
ax.set_title("ANGPTL3 knockdown passes the gate; PCSK9 does not", loc="left", fontsize=10)
save(fig, "fig2_knockdown_gate")

# 3. Volcano plots
summ = pd.read_csv(f"{R}/de/de_summary.csv").set_index("contrast")
fig, axes = plt.subplots(1, 3, figsize=(10, 3.4), sharey=True)
for ax, arm in zip(axes, ["ANGPTL3", "PCSK9", "DOUBLE"]):
    c = f"{arm}_vs_CTRL"
    d = pd.read_csv(f"{R}/de/{c}.csv").dropna(subset=["padj"])
    y = -np.log10(d.pvalue.clip(lower=1e-60))
    sig = d.padj < 0.05
    ax.scatter(d.log2FC[~sig], y[~sig], s=2, color="#c8c8c8", rasterized=True)
    ax.scatter(d.log2FC[sig], y[sig], s=3, color=ARM[arm], rasterized=True)
    for gname in ["ANGPTL3", "PCSK9", "LDLR", "SERPINA1", "LMAN1"]:
        r = d[d.symbol == gname]
        if len(r) and r.padj.iloc[0] < 0.05:
            left = gname in ("LMAN1", "LDLR")
            ax.annotate(gname, (r.log2FC.iloc[0], y[r.index[0]]), fontsize=7,
                        xytext=(4, -9) if left else (4, 4), textcoords="offset points",
                        arrowprops=dict(arrowstyle="-", lw=0.4, color="#555"))
    gate = summ.loc[c, "knockdown_gate"]
    ax.set_title(f"{ARM_LABEL[arm]} vs control\n{summ.loc[c, 'n_sig']:,} genes at 5% FDR"
                 + ("\nknockdown gate passed" if gate == "passed" else "\npartial PCSK9 knockdown"),
                 loc="left", fontsize=9)
    ax.set_xlabel("Shrunken log2 fold change")
    ax.set_xlim(-3, 3)
axes[0].set_ylabel("-log10 P (capped at 60)")
save(fig, "fig3_volcano")

# 4. Specificity of the ANGPTL3-arm Hallmark signal
sp = pd.read_csv(f"{R}/specificity/pathway_specificity.csv")
h = sp[sp.collection == "hallmark"].sort_values("NES")
VC = {"specific": "#0072B2", "partly shared": "#E69F00", "shared": "#999999"}
fig, ax = plt.subplots(figsize=(6.4, 3.8))
yy = np.arange(len(h))
for i, (_, r) in enumerate(h.iterrows()):
    ax.plot([r.NES, r.NES_vs_PCSK9_arm], [i, i], color="#d0d0d0", lw=1, zorder=1)
    ax.scatter(r.NES, i, s=42, color=VC[r.verdict], zorder=2)
    ax.scatter(r.NES_vs_PCSK9_arm, i, s=42, facecolor="white", edgecolor=VC[r.verdict],
               lw=1.3, zorder=2)
ax.axvline(0, color="black", lw=0.6)
ax.set_yticks(yy)
ax.set_yticklabels(h.pathway.str.replace("HALLMARK_", "").str.replace("_", " ").str.capitalize()
                   .str.replace("Tnfa signaling via nfkb", "TNFα signaling via NF-κB")
                   .str.replace("Mtorc1", "mTORC1").str.replace("Myc", "MYC")
                   .str.replace("G2m", "G2M").str.replace("E2f", "E2F")
                   .str.replace("Uv response dn", "UV response (down)"))
ax.set_xlabel("Normalised enrichment score")
from matplotlib.lines import Line2D
hd = [Line2D([], [], marker="o", ls="", color="#444", label="vs scramble control"),
      Line2D([], [], marker="o", ls="", markerfacecolor="white", color="#444",
             label="vs PCSK9 siRNA arm")]
hd += [Line2D([], [], marker="s", ls="", color=c, label=v) for v, c in VC.items()]
ax.legend(handles=hd, frameon=False, fontsize=7.5, loc="center left", bbox_to_anchor=(1.0, 0.5))
ax.set_title("ANGPTL3 siRNA: Hallmark sets significant vs control,\nre-tested against the PCSK9 "
             "siRNA arm (post hoc)", loc="left", fontsize=10)
save(fig, "fig4_hallmark_specificity")
print("wrote", sorted(os.listdir(OUT)))
