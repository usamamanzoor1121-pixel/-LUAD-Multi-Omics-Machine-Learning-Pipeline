"""Generate the figure set.

Eight figures, numbered in the order they are discussed in the study.

Design rules applied uniformly: a colourblind-safe categorical palette in fixed order,
validated for colour-vision-deficiency separation; tumour and increased expression in
vermillion, adjacent normal and decreased expression in blue throughout; a single value
axis per panel; and a legend or direct labels wherever two or more series appear, so
category identity is never conveyed by colour alone.

Inputs   results/tables/*, data/processed/*
Outputs  results/figures/Figure1..8 (300 dpi PNG and vector PDF)
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats

warnings.filterwarnings("ignore")

# ---- release layout -------------------------------------------------------
# ROOT is the repository root (this file lives at scripts/<stage>/<name>.py).
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
MANIFESTS = DATA / "manifests"      # GDC manifests and clinical case table
RAW = MANIFESTS                     # manifests/clinical are read from here
RAWDIR = DATA / "raw"               # downloaded GDC payloads (not in version control)
PROC = DATA / "processed"           # derived matrices and sample metadata
PROCF = PROC
OUT = PROC
ANNO = DATA / "annotation"          # array annotation (downloaded, not in version control)
RESULTS_DIR = ROOT / "results"
TABLES = RESULTS_DIR / "tables"
RESULTS = TABLES
RES = TABLES
R = TABLES
FULL = TABLES
CORR = TABLES
TAB = TABLES
EXT = ROOT
FIG = RESULTS_DIR / "figures"
FIGDIR = FIG
GSDIR = RESULTS_DIR / "genesets"
GENESETS = GSDIR
LOGS = RESULTS_DIR / "logs"
# ---------------------------------------------------------------------------

CAT = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9"]
UP, DOWN, NS = "#D55E00", "#0072B2", "#BBBBBB"
INK, INK2, MUTED, GRID = "#222222", "#555555", "#8A8A8A", "#E3E3E3"

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "DejaVu Sans", "font.size": 8.5,
    "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.labelsize": 8.5,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.7, "axes.labelcolor": INK,
    "axes.titlecolor": INK, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": GRID, "grid.linewidth": 0.5,
    "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.frameon": False, "legend.fontsize": 7.5, "lines.linewidth": 2.0,
})

MISSING = ["not reported", "Not Reported", "unknown", "Unknown", "--"]


def log(m: str = "") -> None:
    print(m, flush=True)


def tidy(ax, xgrid=False, ygrid=True):
    ax.spines[["top", "right"]].set_visible(False)
    if xgrid and not ygrid:
        ax.grid(axis="x", color=GRID, linewidth=0.5)
    elif ygrid and not xgrid:
        ax.grid(axis="y", color=GRID, linewidth=0.5)
    return ax


def panel(ax, letter, title=None):
    ax.text(-0.16, 1.06, letter, transform=ax.transAxes, fontsize=11,
            fontweight="bold", color=INK, va="bottom", ha="left")
    if title:
        ax.set_title(title, loc="left", pad=6)


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}")
    plt.close(fig)
    log(f"  wrote {name}.png / .pdf")


# ======================================================== Figure 1
def fig1():
    log("\nFigure 1: study cohort and data")
    fig = plt.figure(figsize=(7.2, 6.3))
    gs = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.34)

    # (a) samples per modality
    ax = fig.add_subplot(gs[0, 0])
    labels = ["RNA-Seq", "DNA\nmethylation", "Somatic\nmutation"]
    tum = [517, 458, 557]
    nor = [59, 32, 0]
    x = np.arange(3); w = 0.38
    ax.bar(x - w / 2 - 0.01, tum, w, color=UP, label="Primary tumour")
    ax.bar(x + w / 2 + 0.01, nor, w, color=DOWN, label="Adjacent normal")
    for i, (t, n) in enumerate(zip(tum, nor)):
        ax.text(i - w / 2 - 0.01, t + 12, str(t), ha="center", fontsize=7, color=INK)
        if n:
            ax.text(i + w / 2 + 0.01, n + 12, str(n), ha="center", fontsize=7, color=INK)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7.2)
    ax.set_ylabel("Samples analysed"); ax.set_ylim(0, 660)
    ax.legend(loc="upper left")
    tidy(ax); panel(ax, "a", "Samples by assay")

    # (b) clinical composition of the analysed cohort
    #
    # A formal analysed-vs-excluded comparison is not informative here: of the 68
    # GDC cases without RNA-Seq, only 5 carry any populated clinical field (2 for
    # stage), so the comparison group is too small to estimate from. The panel
    # therefore reports the composition of the analysed cohort itself, which is
    # what a reader needs to judge generalisability.
    ax = fig.add_subplot(gs[0, 1])
    clin = pd.read_csv(RAW / "clinical_cases.csv").replace(MISSING, np.nan)
    meta = pd.read_csv(PROCF / "rnaseq_sample_metadata.csv")
    ids = set(meta.loc[meta.sample_type == "Primary Tumor", "case_submitter_id"])
    sub = clin[clin.submitter_id.isin(ids)]

    def stage_of(s):
        if pd.isna(s):
            return None
        s = str(s)
        for k in ("Stage IV", "Stage III", "Stage II", "Stage I"):
            if s.startswith(k):
                return k.replace("Stage ", "")
        return None

    st = sub.ajcc_pathologic_stage.map(stage_of).dropna()
    counts = st.value_counts().reindex(["I", "II", "III", "IV"]).fillna(0).astype(int)
    ax.bar(np.arange(4), counts.values, color=CAT[0], width=0.6)
    for i, v in enumerate(counts.values):
        ax.text(i, v + 5, f"{v}\n({100 * v / counts.sum():.0f}%)", ha="center",
                fontsize=6.8, color=INK)
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels(["I", "II", "III", "IV"], fontsize=8)
    ax.set_xlabel("AJCC pathologic stage")
    ax.set_ylabel("Patients")
    ax.set_ylim(0, counts.max() * 1.32)
    never = (sub.tobacco_smoking_status == "Lifelong Non-Smoker").sum()
    doc_s = int(sub.tobacco_smoking_status.notna().sum())
    ax.text(0.97, 0.97,
            f"stage documented {int(counts.sum())}/{len(sub)}\n"
            f"never-smokers {never}/{doc_s}\n"
            f"deceased {(sub.vital_status == 'Dead').sum()}/{len(sub)}",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.6, color=INK2)
    tidy(ax)
    panel(ax, "b", "Clinical composition")

    # (c) PCA
    ax = fig.add_subplot(gs[1, :])
    log("    computing PCA on the 2,000 most variable genes ...")
    expr = pd.read_csv(PROC / "LUAD_log2_normalized.csv", index_col=0)
    v = expr.var(axis=1).nlargest(2000).index
    X = expr.loc[v].T.values
    X = X - X.mean(axis=0)
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    pcs = U[:, :2] * S[:2]
    ev = (S ** 2 / (S ** 2).sum())[:2] * 100
    meta2 = pd.read_csv(PROCF / "rnaseq_sample_metadata.csv").set_index("sample_submitter_id")
    st = meta2.loc[expr.columns, "sample_type"].values
    for lab, col, name in [("Primary Tumor", UP, "Primary tumour"),
                           ("Solid Tissue Normal", DOWN, "Adjacent normal")]:
        m = st == lab
        ax.scatter(pcs[m, 0], pcs[m, 1], s=11, color=col, alpha=0.75,
                   linewidths=0, label=f"{name} (n={int(m.sum())})")
    ax.set_xlabel(f"PC1 ({ev[0]:.1f}% of variance)")
    ax.set_ylabel(f"PC2 ({ev[1]:.1f}%)")
    ax.legend(loc="best", markerscale=2.2)
    tidy(ax, xgrid=True, ygrid=True)
    panel(ax, "c", "Principal component analysis of expression")
    save(fig, "Figure1_cohort_and_data")


# ======================================================== Figure 2
def fig2():
    log("\nFigure 2: transcriptomic landscape")
    deg = pd.read_csv(FULL / "LUAD_DEG_results.csv")
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.36)

    ax = fig.add_subplot(gs[0, :])
    d = deg[deg.padj.notna()].copy()
    d["nlp"] = -np.log10(d.padj.clip(lower=1e-300))
    for sub, col, lab in [(d[d.regulation == "NS"], NS, "Not significant"),
                          (d[d.regulation == "DOWN"], DOWN, "Lower in tumour"),
                          (d[d.regulation == "UP"], UP, "Higher in tumour")]:
        ax.scatter(sub.log2FC, sub.nlp, s=3, color=col, alpha=0.5, linewidths=0,
                   label=f"{lab} (n={len(sub):,})")
    for xv in (-1.5, 1.5):
        ax.axvline(xv, color=MUTED, lw=0.7, ls=":")
    ax.axhline(-np.log10(0.05), color=MUTED, lw=0.7, ls=":")
    for g in ["SFTPC", "AGER", "FABP4", "FAM83A", "PYCR1", "TOP2A", "MAGEA6"]:
        h = d[d.gene_name == g]
        if len(h):
            ax.annotate(g, (h.log2FC.iloc[0], h.nlp.iloc[0]), fontsize=6.5, color=INK,
                        xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("log$_2$ fold change (tumour / adjacent normal)")
    ax.set_ylabel("$-$log$_{10}$ adjusted $p$")
    ax.set_xlim(-12, 14)
    ax.legend(loc="upper left", markerscale=3)
    tidy(ax, ygrid=True); panel(ax, "a", "Differential expression, 517 tumours vs 59 normals")

    # (b) biotype composition
    ax = fig.add_subplot(gs[1, 0])
    sig = deg[deg.regulation != "NS"]
    pc = int((sig.gene_type == "protein_coding").sum())
    lnc = int((sig.gene_type == "lncRNA").sum())
    ig = int(sig.gene_type.str.startswith("IG_", na=False).sum())
    ps = int((sig.gene_type.str.contains("pseudogene", na=False)
              & ~sig.gene_type.str.startswith("IG_")).sum())
    oth = len(sig) - pc - lnc - ig - ps
    comp = [("Protein-coding", pc, CAT[0]), ("lncRNA", lnc, CAT[1]),
            ("Pseudogene", ps, CAT[2]), ("Immunoglobulin", ig, CAT[3]),
            ("Other", oth, MUTED)]
    ax.barh(np.arange(len(comp)), [c[1] for c in comp],
            color=[c[2] for c in comp], height=0.62)
    for i, c in enumerate(comp):
        ax.text(c[1] + 60, i, f"{c[1]:,} ({100 * c[1] / len(sig):.1f}%)",
                va="center", fontsize=7, color=INK)
    ax.set_yticks(np.arange(len(comp)))
    ax.set_yticklabels([c[0] for c in comp], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, 3900)
    ax.set_xlabel(f"Differentially expressed features (n={len(sig):,})")
    tidy(ax, xgrid=True, ygrid=False)
    panel(ax, "b", "Composition by gene biotype")

    # (c) top genes
    ax = fig.add_subplot(gs[1, 1])
    pcs = sig[sig.gene_type == "protein_coding"]
    top = pd.concat([pcs.nlargest(8, "log2FC"), pcs.nsmallest(8, "log2FC")])
    top = top.sort_values("log2FC")
    cols = [UP if v > 0 else DOWN for v in top.log2FC]
    ax.barh(np.arange(len(top)), top.log2FC, color=cols, height=0.68)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_yticks(np.arange(len(top)))
    ax.set_yticklabels(top.gene_name, fontsize=6.6)
    ax.set_xlabel("log$_2$ fold change")
    tidy(ax, xgrid=True, ygrid=False)
    panel(ax, "c", "Most changed protein-coding genes")
    save(fig, "Figure2_transcriptomic_landscape")


# ======================================================== Figure 3
def fig3():
    log("\nFigure 3: non-coding transcripts and the immune component")
    deg = pd.read_csv(FULL / "LUAD_DEG_results.csv")
    sig = deg[deg.regulation != "NS"]
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.52, wspace=0.38)

    # (b) Ig directionality  -- placed second to match the order of discussion
    ax = fig.add_subplot(gs[0, 1])
    ig = sig[sig.gene_type.str.startswith("IG_", na=False)]
    other = sig[~sig.gene_type.str.startswith("IG_", na=False)]
    parts = ax.violinplot([other.log2FC.values, ig.log2FC.values], positions=[0, 1],
                          widths=0.7, showextrema=False, showmedians=True)
    for pc_, c in zip(parts["bodies"], [MUTED, CAT[3]]):
        pc_.set_facecolor(c); pc_.set_alpha(0.75); pc_.set_edgecolor("none")
    parts["cmedians"].set_color(INK); parts["cmedians"].set_linewidth(1.4)
    ax.axhline(0, color=INK2, lw=0.8, ls="--")
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"All other\nbiotypes\n(n={len(other):,})",
                        f"Immunoglobulin\nsegments\n(n={len(ig)})"], fontsize=7)
    ax.set_ylabel("log$_2$ fold change")
    ax.text(1, ig.log2FC.max() + 0.6, "all higher in tumour", ha="center",
            fontsize=7, color=INK, fontweight="bold")
    tidy(ax); panel(ax, "b", "Immunoglobulin segments")

    # (a) lncRNA panel -- discussed first in the text
    ax = fig.add_subplot(gs[0, 0])
    try:
        p = pd.read_csv(R / "lncrna_known_luad_panel.csv")
        p = p[p.significant].sort_values("log2FC")
        cols = [UP if v > 0 else DOWN for v in p.log2FC]
        ax.barh(np.arange(len(p)), p.log2FC, color=cols, height=0.7)
        ax.axvline(0, color=INK2, lw=0.8)
        ax.set_yticks(np.arange(len(p)))
        ax.set_yticklabels(p.lncRNA, fontsize=6.3)
        ax.set_xlabel("log$_2$ fold change")
        n_test = int(pd.read_csv(R / "lncrna_known_luad_panel.csv").tested.sum())
        ax.text(0.97, 0.04, f"{len(p)} of {n_test} testable\npanel members recovered",
                transform=ax.transAxes, ha="right", fontsize=6.6, color=INK2)
        tidy(ax, xgrid=True, ygrid=False)
    except FileNotFoundError:
        pass
    panel(ax, "a", "Literature-curated LUAD lncRNAs")

    # (c) Ig marker specificity
    ax = fig.add_subplot(gs[1, :])
    c = pd.read_csv(R / "immunoglobulin_marker_correlations.csv")
    c = c[c.available].copy()
    order = {"PLASMA_CELL": 0, "B_LINEAGE": 1, "SPECIFICITY": 2}
    c["o"] = c.panel.map(order)
    c = c.sort_values(["o", "spearman_rho"], ascending=[True, False]).reset_index(drop=True)
    cmap = {"PLASMA_CELL": CAT[1], "B_LINEAGE": CAT[0], "SPECIFICITY": MUTED}
    ax.bar(np.arange(len(c)), c.spearman_rho, color=[cmap[p] for p in c.panel], width=0.68)
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xticks(np.arange(len(c)))
    ax.set_xticklabels(c.marker, rotation=90, fontsize=6.4)
    ax.set_ylabel("Spearman $\\rho$ with\nimmunoglobulin score")
    ax.set_ylim(-0.35, 1.08)
    handles = [Line2D([0], [0], marker="s", color="none", markerfacecolor=cmap[k],
                      markersize=7, label=lab)
               for k, lab in [("PLASMA_CELL", "Plasma-cell markers"),
                              ("B_LINEAGE", "B-cell markers"),
                              ("SPECIFICITY", "Other lineages")]]
    ax.legend(handles=handles, loc="upper right")
    for mk, dy in [("MZB1", -16), ("EPCAM", 12)]:
        h = c[c.marker == mk]
        if len(h):
            ax.annotate(f"{mk} $\\rho$={h.spearman_rho.iloc[0]:+.2f}",
                        (h.index[0], h.spearman_rho.iloc[0]), xytext=(10, dy),
                        textcoords="offset points", ha="left", fontsize=6.5, color=INK)
    tidy(ax)
    panel(ax, "c", "Immunoglobulin score vs lineage markers across 517 tumours")
    save(fig, "Figure3_noncoding_and_immune")


# ======================================================== Figure 4
def fig4():
    log("\nFigure 4: transcriptional programmes")
    fig = plt.figure(figsize=(7.2, 7.0))
    gs = fig.add_gridspec(2, 2, hspace=0.55, wspace=0.38)

    ax = fig.add_subplot(gs[0, :])
    gk = pd.read_csv(FULL / "gsea_KEGG_2021_Human.csv")
    gk = gk[gk["FDR q-val"] < 0.05]
    gk = gk.reindex(gk.NES.abs().sort_values(ascending=False).index).head(14).sort_values("NES")
    ax.barh(np.arange(len(gk)), gk.NES, color=[UP if v > 0 else DOWN for v in gk.NES],
            height=0.68)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_yticks(np.arange(len(gk)))
    ax.set_yticklabels([t[:46] for t in gk.Term], fontsize=6.8)
    ax.set_xlabel("Normalised enrichment score (GSEA)")
    handles = [Line2D([0], [0], marker="s", color="none", markerfacecolor=UP,
                      markersize=7, label="Enriched in tumour"),
               Line2D([0], [0], marker="s", color="none", markerfacecolor=DOWN,
                      markersize=7, label="Depleted in tumour")]
    ax.legend(handles=handles, loc="lower right")
    tidy(ax, xgrid=True, ygrid=False)
    panel(ax, "a", "Rank-based enrichment, KEGG")

    ax = fig.add_subplot(gs[1, 0])
    cv = pd.read_csv(FULL / "gsea_vs_ora_comparison.csv")
    lab = [f"{r.library.split('_')[0]}\n{r.direction}" for _, r in cv.iterrows()]
    x = np.arange(len(cv)); w = 0.26
    ax.bar(x - w, cv.ora_only, w, color=CAT[3], label="Over-representation only")
    ax.bar(x, cv.in_both, w, color=CAT[2], label="Both methods")
    ax.bar(x + w, cv.gsea_only, w, color=CAT[5], label="GSEA only")
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=6.8)
    ax.set_ylabel("Significant terms")
    ax.legend(loc="upper left")
    tidy(ax); panel(ax, "b", "Agreement between methods")

    ax = fig.add_subplot(gs[1, 1])
    h = pd.read_csv(FULL / "enrichment_histone_depletion.csv")
    h = h[h.library == "KEGG_2021_Human"].set_index("term")
    short = {"Systemic lupus erythematosus": "Systemic lupus\nerythematosus",
             "Alcoholism": "Alcoholism",
             "Neutrophil extracellular trap formation": "Neutrophil extra-\ncellular trap formation",
             "Maturity onset diabetes of the young": "Maturity onset\ndiabetes of the young",
             "Cell cycle": "Cell cycle"}
    terms = [t for t in short if t in h.index]
    y = np.arange(len(terms))
    fv = [-np.log10(max(h.loc[t, "padj_full"], 1e-30)) for t in terms]
    dv = [-np.log10(max(h.loc[t, "padj_depleted"], 1e-30)) for t in terms]
    ax.barh(y + 0.19, fv, 0.34, color=CAT[3], label="All higher-expressed genes")
    ax.barh(y - 0.19, dv, 0.34, color=CAT[0], label="Histone genes excluded")
    for i, v in enumerate(dv):
        if v < 0.05:
            ax.text(0.12, i - 0.19, "no longer significant", va="center",
                    fontsize=6.2, color=CAT[0], fontweight="bold")
    ax.axvline(-np.log10(0.05), color=INK2, lw=0.9, ls="--")
    ax.set_yticks(y); ax.set_yticklabels([short[t] for t in terms], fontsize=6.5)
    ax.set_ylim(len(terms) - 0.4, -1.25)
    ax.set_xlim(0, 7.2)
    ax.set_xlabel("$-$log$_{10}$ adjusted $p$  (dashed: FDR 0.05)")
    ax.legend(loc="upper right")
    tidy(ax, xgrid=True, ygrid=False)
    panel(ax, "c", "Histone-family contribution")
    save(fig, "Figure4_transcriptional_programmes")


# ======================================================== Figure 5
def fig5():
    log("\nFigure 5: protein-interaction network")
    edges = pd.read_csv(FULL / "LUAD_ppi_edges.csv")
    hubs = pd.read_csv(FULL / "LUAD_hub_genes.csv")
    G = nx.Graph(); G.add_edges_from(zip(edges.preferredName_A, edges.preferredName_B))
    G.remove_edges_from(nx.selfloop_edges(G))
    reg = dict(zip(hubs.gene, hubs.regulation)); degs = dict(G.degree())
    fig, ax = plt.subplots(figsize=(7.6, 6.6))
    pos = nx.spring_layout(G, seed=42, k=0.95, iterations=400)
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color="#D9D9D9", width=0.8)
    for lab, col, name in [("UP", UP, "Higher in tumour"), ("DOWN", DOWN, "Lower in tumour")]:
        nodes = [n for n in G.nodes if reg.get(n) == lab]
        nx.draw_networkx_nodes(G, pos, nodelist=nodes, ax=ax,
                               node_size=[28 + 26 * degs[n] for n in nodes],
                               node_color=col, edgecolors="white", linewidths=0.8,
                               label=name)
    unk = [n for n in G.nodes if reg.get(n) not in ("UP", "DOWN")]
    if unk:
        nx.draw_networkx_nodes(G, pos, nodelist=unk, ax=ax,
                               node_size=[28 + 26 * degs[n] for n in unk],
                               node_color=MUTED, edgecolors="white", linewidths=0.8)
    top = hubs.nlargest(20, "degree").gene.tolist()
    texts = [ax.text(pos[n][0], pos[n][1], n, fontsize=6.8, color=INK, zorder=5)
             for n in top if n in G]
    try:
        from adjustText import adjust_text
        adjust_text(texts, ax=ax, expand=(1.7, 1.9), force_text=(0.6, 0.9),
                    force_static=(0.3, 0.5),
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5, alpha=0.8))
    except Exception:
        pass
    ax.legend(loc="upper left", scatterpoints=1)
    ax.set_title(f"Interaction network of the 300 most strongly dysregulated protein-coding "
                 f"genes\n{G.number_of_nodes()} nodes, {G.number_of_edges()} edges "
                 f"(confidence $\\geq$0.70); node size $\\propto$ degree; 20 highest-degree "
                 f"genes labelled", loc="left", fontsize=9)
    ax.axis("off")
    save(fig, "Figure5_interaction_network")


# ======================================================== Figure 6
def fig6():
    log("\nFigure 6: somatic mutation landscape and selection")
    g = pd.read_csv(R / "mutation_gene_length_and_selection.csv")
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.52, wspace=0.36)

    ax = fig.add_subplot(gs[0, 0])
    t = g.nlargest(15, "pct_patients").iloc[::-1]
    sel = (t.binom_padj < 0.05).fillna(False)
    ax.barh(np.arange(len(t)), t.pct_patients,
            color=[CAT[1] if s else MUTED for s in sel], height=0.66)
    ax.set_yticks(np.arange(len(t))); ax.set_yticklabels(t.gene, fontsize=7)
    ax.set_xlabel("Patients with a non-synonymous variant (%)")
    handles = [Line2D([0], [0], marker="s", color="none", markerfacecolor=CAT[1],
                      markersize=7, label="Excess non-synonymous (FDR<0.05)"),
               Line2D([0], [0], marker="s", color="none", markerfacecolor=MUTED,
                      markersize=7, label="Ratio consistent with neutrality")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    tidy(ax, xgrid=True, ygrid=False); panel(ax, "a", "Most frequently mutated genes")

    ax = fig.add_subplot(gs[0, 1])
    d = g[(g.cds_length_bp.notna()) & (g.n_patients_mutated >= 5)]
    ax.scatter(d.cds_length_bp, d.pct_patients, s=5, color=MUTED, alpha=0.35, linewidths=0)
    for gene, col in [("TTN", CAT[0]), ("MUC16", CAT[0]), ("RYR2", CAT[0]),
                      ("USH2A", CAT[0]), ("TP53", CAT[1]), ("KRAS", CAT[1]),
                      ("KEAP1", CAT[1]), ("EGFR", CAT[1]), ("STK11", CAT[1])]:
        h = d[d.gene == gene]
        if len(h):
            ax.scatter(h.cds_length_bp, h.pct_patients, s=28, color=col, zorder=3,
                       edgecolors="white", linewidths=0.6)
            ax.annotate(gene, (h.cds_length_bp.iloc[0], h.pct_patients.iloc[0]),
                        xytext=(4, 3), textcoords="offset points", fontsize=6.5, color=INK)
    ax.set_xscale("log")
    ax.set_xlabel("Coding sequence length (bp)")
    ax.set_ylabel("Patients mutated (%)")
    tidy(ax); panel(ax, "b", "Frequency scales with gene length")

    ax = fig.add_subplot(gs[1, 0])
    d2 = g[g.binom_padj.notna() & g.nonsyn_syn_ratio.notna()].copy()
    base = 3.47
    ax.scatter(d2.nonsyn_syn_ratio.clip(upper=130),
               -np.log10(d2.binom_padj.clip(lower=1e-30)),
               s=5, color=MUTED, alpha=0.35, linewidths=0)
    for gene, col, off in [("TP53", CAT[1], (6, 2)), ("KEAP1", CAT[1], (6, 2)),
                           ("EGFR", CAT[1], (6, 4)), ("BRAF", CAT[1], (6, -10)),
                           ("STK11", CAT[1], (-30, 6)), ("ATM", CAT[1], (4, -12)),
                           ("TTN", CAT[0], (-6, 10)), ("MUC16", CAT[0], (-34, -2)),
                           ("RYR2", CAT[0], (-4, -14)), ("USH2A", CAT[0], (10, -8))]:
        h = d2[d2.gene == gene]
        if len(h):
            xv = min(h.nonsyn_syn_ratio.iloc[0], 130)
            yv = -np.log10(max(h.binom_padj.iloc[0], 1e-30))
            ax.scatter(xv, yv, s=28, color=col, zorder=3, edgecolors="white", linewidths=0.6)
            ax.annotate(gene, (xv, yv), xytext=off, textcoords="offset points",
                        fontsize=6.5, color=INK, zorder=4)
    ax.set_ylim(-3.2, 30)
    ax.axvline(base, color=INK2, lw=0.9, ls="--")
    ax.text(base * 1.15, 22, f"cohort ratio {base:.2f}", fontsize=6.3, color=INK2,
            rotation=90, va="center")
    ax.axhline(-np.log10(0.05), color=MUTED, lw=0.7, ls=":")
    ax.set_xscale("log")
    ax.set_xlabel("Non-synonymous : synonymous ratio")
    ax.set_ylabel("$-$log$_{10}$ adjusted $p$")
    tidy(ax); panel(ax, "c", "Evidence of selection")

    ax = fig.add_subplot(gs[1, 1])
    t2 = pd.read_csv(CORR / "LUAD_TMB.csv")
    ax.hist(t2.TMB_per_Mb_UNION.clip(upper=40), bins=np.linspace(0, 40, 45), color=MUTED)
    thr = np.percentile(t2.TMB_per_Mb_UNION, 90)
    ax.axvline(thr, color=CAT[1], lw=1.2, ls="--")
    ax.text(thr + 0.8, ax.get_ylim()[1] * 0.80,
            f"90th percentile\n{thr:.2f}/Mb", fontsize=6.6, color=CAT[1])
    ax.set_xlabel("Tumour mutational burden (mutations / Mb)")
    ax.set_ylabel("Patients")
    ax.text(0.97, 0.52, f"median {t2.TMB_per_Mb_UNION.median():.2f}/Mb\nn={len(t2)} patients",
            transform=ax.transAxes, ha="right", fontsize=7, color=INK)
    tidy(ax); panel(ax, "d", "Tumour mutational burden")
    save(fig, "Figure6_mutation_and_selection")


# ======================================================== Figure 7
def fig7():
    log("\nFigure 7: DNA methylation and methylation-expression relationships")
    dmp = pd.read_csv(FULL / "LUAD_methylation_dmp.csv.gz")
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.36)

    ax = fig.add_subplot(gs[0, 0])
    ax.hist(dmp.delta_beta, bins=120, color=MUTED)
    ax.axvline(0.2, color=UP, lw=1.0, ls="--"); ax.axvline(-0.2, color=DOWN, lw=1.0, ls="--")
    nh = int((dmp.status == "Hypermethylated").sum()); no = int((dmp.status == "Hypomethylated").sum())
    ax.text(0.97, 0.95, f"hyper: {nh:,}\nhypo: {no:,}", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.5, color=INK)
    ax.set_xlabel(r"$\Delta\beta$ (tumour $-$ normal)"); ax.set_ylabel("Probes")
    ax.set_yscale("log")
    tidy(ax); panel(ax, "a", "Differential methylation")

    ax = fig.add_subplot(gs[0, 1])
    cnt = pd.crosstab(dmp.region, dmp.status)
    cnt = cnt.reindex([r for r in ["promoter", "gene_body", "intergenic"] if r in cnt.index])
    pct = cnt.div(cnt.sum(axis=1), axis=0) * 100
    x = np.arange(len(pct)); w = 0.36
    ax.bar(x - w / 2 - 0.01, pct["Hypermethylated"], w, color=UP, label="Hypermethylated")
    ax.bar(x + w / 2 + 0.01, pct["Hypomethylated"], w, color=DOWN, label="Hypomethylated")
    for i, r in enumerate(pct.index):
        ratio = cnt.loc[r, "Hypermethylated"] / cnt.loc[r, "Hypomethylated"]
        top = max(pct.loc[r, "Hypermethylated"], pct.loc[r, "Hypomethylated"])
        ax.text(i, top + 0.18, f"{ratio:.2f}:1", ha="center", fontsize=6.8,
                color=INK, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([i.replace("_", " ") for i in pct.index], fontsize=7)
    ax.set_ylabel("Probes in region (%)")
    ax.set_ylim(0, pct[["Hypermethylated", "Hypomethylated"]].to_numpy().max() * 1.35)
    ax.legend(loc="upper right")
    ax.text(0.5, -0.28, "bold: hyper:hypo ratio", transform=ax.transAxes, ha="center",
            fontsize=6.3, color=INK2)
    tidy(ax); panel(ax, "b", "Change by genomic context")

    ax = fig.add_subplot(gs[1, :])
    it = pd.read_csv(FULL / "integration_gene_methylation_expression.csv")
    for reg, col, lab in [("promoter", CAT[1], "Promoter probes"),
                          ("gene_body", CAT[0], "Gene-body probes (positional control)"),
                          ("promoter_permuted", MUTED, "Promoter, labels permuted (null)")]:
        sub = it[it.region == reg]
        if len(sub):
            ax.hist(sub.spearman_rho, bins=70, histtype="step", linewidth=1.8, color=col,
                    density=True,
                    label=f"{lab}  (median $\\rho$={sub.spearman_rho.median():+.3f}, "
                          f"n={len(sub):,})")
    ax.axvline(0, color=INK2, lw=0.9, ls="--")
    ax.set_xlabel("Spearman $\\rho$ between gene-level methylation and expression "
                  "across 455 matched tumours")
    ax.set_ylabel("Density")
    ax.legend(loc="upper left")
    tidy(ax); panel(ax, "c", "Methylation-expression relationship")
    save(fig, "Figure7_methylation_and_integration")


# ======================================================== Figure 8
def fig8():
    log("\nFigure 8: survival")
    s = pd.read_csv(FULL / "survival_curated_panel.csv")
    s = s[s.status == "FIT"]
    fig = plt.figure(figsize=(7.2, 3.4))
    gs = fig.add_gridspec(1, 2, wspace=0.44, width_ratios=[1.15, 1])

    ax = fig.add_subplot(gs[0, 0])
    d = s.sort_values("cox_age_HR")
    y = np.arange(len(d))
    ax.errorbar(d.cox_age_HR, y,
                xerr=[d.cox_age_HR - d.cox_age_CI_low, d.cox_age_CI_high - d.cox_age_HR],
                fmt="o", ms=4, color=CAT[0], ecolor=MUTED, elinewidth=1.0, capsize=0)
    ax.axvline(1, color=INK2, lw=0.9, ls="--")
    for v in (1 / 1.515, 1.515):
        ax.axvline(v, color=GRID, lw=0.9, ls=":")
    ax.set_yticks(y); ax.set_yticklabels(d.gene, fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(0.55, 2.6)
    ax.set_xlabel("Hazard ratio per unit log$_2$ expression (95% CI)")
    for _, r in d[d.cox_age_padj < 0.05].iterrows():
        i = list(d.gene).index(r.gene)
        ax.annotate(f"FDR $p$={r.cox_age_padj:.3f}", (r.cox_age_CI_high, i),
                    xytext=(6, -2), textcoords="offset points", fontsize=6.5,
                    color=INK, fontweight="bold")
    ax.text(0.0, -0.30, "dotted: smallest hazard ratio detectable at 80% power (1.52 / 0.66)",
            transform=ax.transAxes, fontsize=6.3, color=INK2)
    tidy(ax, xgrid=True, ygrid=False)
    panel(ax, "a", f"Candidate genes (n={int(d.n.iloc[0])}, {int(d.events.iloc[0])} events)")

    ax = fig.add_subplot(gs[0, 1])
    specs = [("Log-rank\n(median split)", "logrank_padj"),
             ("Cox\n(age)", "cox_age_padj"),
             ("Cox\n(age + stage)", "cox_agestage_padj")]
    counts = [int((s[c] < 0.05).sum()) for _, c in specs]
    ax.bar(np.arange(len(specs)), counts, color=[MUTED, CAT[1], MUTED], width=0.55)
    for i, v in enumerate(counts):
        ax.text(i, v + 0.06, f"{v}/15", ha="center", fontsize=8, color=INK, fontweight="bold")
    ax.set_xticks(np.arange(len(specs)))
    ax.set_xticklabels([n for n, _ in specs], fontsize=7)
    ax.set_ylabel("Genes with FDR $p$<0.05"); ax.set_ylim(0, 2.4); ax.set_yticks([0, 1, 2])
    ax.text(0.5, 0.95, "no gene is significant under all\nthree prespecified specifications",
            transform=ax.transAxes, ha="center", va="top", fontsize=6.6, color=INK2)
    tidy(ax); panel(ax, "b", "Consistency across model specifications")
    save(fig, "Figure8_survival")


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    log("=" * 74); log("Figure generation"); log("=" * 74)
    for fn in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8):
        try:
            fn()
        except Exception as exc:
            log(f"  ERROR in {fn.__name__}: {type(exc).__name__}: {exc}")
            import traceback; traceback.print_exc()
    log(f"\nfigures in {FIG}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
