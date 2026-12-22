"""
RNA-Seq analysis. Needs data/raw/data_mrna_seq_v2_rsem.txt (see data_acquisition.py).
 1) Differential expression between mutated and wild-type patients for a chosen gene
    (Mann-Whitney U on log2(RSEM+1), Benjamini-Hochberg FDR).
 2) Expression-based survival screen (median split, log-rank, FDR).
Usage: python scripts/expression_analysis.py [GENE]     (default: NPM1)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from lifelines.statistics import logrank_test
sys.path.insert(0, str(Path(__file__).resolve().parent))
from survival_analysis import bh_fdr                     # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RSEM = ROOT / "data" / "raw" / "data_mrna_seq_v2_rsem.txt"
TAB = ROOT / "results" / "tables"
N_VARIABLE = 3000


def main(gene="NPM1"):
    if not RSEM.exists():
        print(f"Missing {RSEM}. Download the study from cBioPortal (see data_acquisition.py)."); return
    TAB.mkdir(parents=True, exist_ok=True)
    expr = pd.read_csv(RSEM, sep="\t").dropna(subset=["Hugo_Symbol"])
    expr = expr.drop(columns=["Entrez_Gene_Id"], errors="ignore").set_index("Hugo_Symbol")
    expr = expr.apply(pd.to_numeric, errors="coerce").dropna(how="all")   # ~3.7k genes are all-NA in this release
    expr = expr.groupby(level=0).mean()                                   # collapse duplicated symbols
    expr.columns = [c[:12] for c in expr.columns]
    # data are batch-normalised RSEM: small negative values (min ~ -1) occur -> clip at 0 before log
    expr = np.log2(expr.clip(lower=0) + 1)
    expr = expr.loc[expr.var(axis=1).sort_values(ascending=False).index[:N_VARIABLE]]   # most variable genes

    t = pd.read_csv(ROOT / "data" / "processed" / "analysis_table.csv", index_col=0)
    ids = [p for p in expr.columns if p in t.index]
    expr, t = expr[ids], t.loc[ids]
    print(f"{len(ids)} patients with expression data")

    if gene in t.columns:
        mut = t[gene] == 1
        rows = []
        for g, v in expr.iterrows():
            a, b = v[mut.values], v[~mut.values]
            rows.append((g, a.mean() - b.mean(), mannwhitneyu(a, b).pvalue))
        de = pd.DataFrame(rows, columns=["gene", "log2FC_mut_vs_wt", "p"])
        de["fdr"] = bh_fdr(de.p.values)
        de.sort_values("p").to_csv(TAB / f"de_{gene}_mutated_vs_wt.csv", index=False)
        FIG = ROOT / "results" / "figures"; FIG.mkdir(parents=True, exist_ok=True)
        sig = de.fdr < 0.05
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.scatter(de.log2FC_mut_vs_wt[~sig], -np.log10(de.p[~sig]), s=5, c="#bbb")
        ax.scatter(de.log2FC_mut_vs_wt[sig], -np.log10(de.p[sig]), s=6, c="#C44E52")
        for _, r in de.nsmallest(10, "p").iterrows():
            ax.annotate(r.gene, (r.log2FC_mut_vs_wt, -np.log10(r.p)), fontsize=7)
        ax.set_xlabel("Mean log2 difference (mutated - wild-type)"); ax.set_ylabel("-log10 p")
        ax.set_title(f"{gene}-mutated vs wild-type (red: FDR<0.05)")
        plt.tight_layout(); fig.savefig(FIG / f"volcano_{gene}.png", dpi=200); plt.close(fig)
        print(f"DE {gene}: {int((de.fdr < 0.05).sum())} genes at FDR<0.05 ({int(mut.sum())} mutated vs {int((~mut).sum())} wt)")

    ts = t.dropna(subset=["time"])
    rows = []
    for g, v in expr[ts.index].iterrows():
        hi = v > v.median()
        rows.append((g, logrank_test(ts.time[hi], ts.time[~hi], ts.event[hi], ts.event[~hi]).p_value))
    sv = pd.DataFrame(rows, columns=["gene", "logrank_p"]); sv["fdr"] = bh_fdr(sv.logrank_p.values)
    sv.sort_values("logrank_p").to_csv(TAB / "expression_survival_screen.csv", index=False)
    print(f"Survival screen: {int((sv.fdr < 0.05).sum())} genes at FDR<0.05")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "NPM1")
