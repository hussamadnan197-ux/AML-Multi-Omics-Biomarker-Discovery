"""
DNA methylation (HM27/HM450 merged beta values) and integration with RNA-Seq and mutations.
Needs data/raw/data_methylation_hm27_hm450_merged.txt and data_mrna_seq_v2_rsem.txt.

 1) Promoter methylation vs expression (Spearman, BH FDR): expected to be mostly negative.
 2) Differential methylation by IDH1/IDH2 and DNMT3A mutation (Mann-Whitney, BH FDR).
    IDH-mutant AML is a known hypermethylator phenotype -> biological sanity check.
 3) Survival screen on gene-level promoter methylation (median split, log-rank, BH FDR).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, rankdata, t as t_dist
from lifelines.statistics import logrank_test
sys.path.insert(0, str(Path(__file__).resolve().parent))
from survival_analysis import bh_fdr                                  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RAW, TAB, FIG = ROOT / "data" / "raw", ROOT / "results" / "tables", ROOT / "results" / "figures"
PROMOTER = r"TSS200|TSS1500|1stExon|5'UTR"


def load_methylation():
    m = pd.read_csv(RAW / "data_methylation_hm27_hm450_merged.txt", sep="\t")
    beta = m.iloc[:, 4:].apply(pd.to_numeric, errors="coerce")
    beta.columns = [c[:12] for c in beta.columns]
    beta.index = m["ENTITY_STABLE_ID"]
    anno = m[["ENTITY_STABLE_ID", "NAME", "DESCRIPTION"]].set_index("ENTITY_STABLE_ID")
    keep = beta.isna().mean(axis=1) <= 0.2
    return beta[keep], anno[keep]


def load_expression():
    e = pd.read_csv(RAW / "data_mrna_seq_v2_rsem.txt", sep="\t").dropna(subset=["Hugo_Symbol"])
    e = e.drop(columns=["Entrez_Gene_Id"], errors="ignore").set_index("Hugo_Symbol")
    e = e.apply(pd.to_numeric, errors="coerce").dropna(how="all").groupby(level=0).mean()
    e.columns = [c[:12] for c in e.columns]
    return np.log2(e.clip(lower=0) + 1)


def impute_rows(df):
    """Fill the (very few) missing values with the row median."""
    return df.apply(lambda r: r.fillna(r.median()), axis=1)


def diff_meth(beta, group):
    X = impute_rows(beta).values
    g = group.values
    a, b = X[:, g], X[:, ~g]
    p = mannwhitneyu(a, b, axis=1).pvalue
    d = pd.DataFrame({"probe": beta.index, "delta_beta_mut_vs_wt": a.mean(1) - b.mean(1), "p": p})
    d["fdr"] = bh_fdr(d.p.values)
    return d


def spearman_rows(X, Y):
    """Row-wise Spearman correlation between matrices X and Y (same shape)."""
    rx, ry = rankdata(X, axis=1), rankdata(Y, axis=1)
    rx -= rx.mean(1, keepdims=True); ry -= ry.mean(1, keepdims=True)
    r = (rx * ry).sum(1) / np.sqrt((rx ** 2).sum(1) * (ry ** 2).sum(1))
    n = X.shape[1]
    tt = r * np.sqrt((n - 2) / np.clip(1 - r ** 2, 1e-12, None))
    return r, 2 * t_dist.sf(np.abs(tt), n - 2)


def main():
    FIG.mkdir(parents=True, exist_ok=True); TAB.mkdir(parents=True, exist_ok=True)
    beta, anno = load_methylation()
    t = pd.read_csv(ROOT / "data" / "processed" / "analysis_table.csv", index_col=0)
    ids = [p for p in beta.columns if p in t.index]
    beta, t = beta[ids], t.loc[ids]
    print(f"{beta.shape[0]} probes x {len(ids)} patients with methylation")

    # ---- 1) promoter methylation vs expression
    prom = anno.DESCRIPTION.fillna("").str.contains(PROMOTER) & anno.NAME.notna()
    gene_meth = beta[prom.values].groupby(anno.NAME[prom]).mean()
    expr = load_expression()
    common_p = [p for p in gene_meth.columns if p in expr.columns]
    genes = gene_meth.index.intersection(expr.index)
    GM = impute_rows(gene_meth.loc[genes, common_p])
    EX = impute_rows(expr.loc[genes, common_p])
    flat = (GM.std(axis=1) > 0) & (EX.std(axis=1) > 0)
    GM, EX = GM[flat], EX[flat]
    r, pv = spearman_rows(GM.values, EX.values)
    rows = list(zip(GM.index, r, pv, [len(common_p)] * len(r)))
    cor = pd.DataFrame(rows, columns=["gene", "spearman_rho", "p", "n"])
    cor["fdr"] = bh_fdr(cor.p.values)
    cor.sort_values("p").to_csv(TAB / "promoter_methylation_vs_expression.csv", index=False)
    sig = cor.fdr < 0.05
    print(f"Expr-meth: {len(cor)} genes tested | FDR<0.05: {int(sig.sum())} "
          f"(negative {int((sig & (cor.spearman_rho < 0)).sum())}, positive {int((sig & (cor.spearman_rho > 0)).sum())})")
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].hist(cor.spearman_rho, bins=50, color="#8172B3"); ax[0].axvline(0, c="k", lw=.8)
    ax[0].set_xlabel("Spearman rho (promoter methylation vs expression)"); ax[0].set_ylabel("Genes")
    top = cor.nsmallest(1, "spearman_rho").iloc[0].gene
    ax[1].scatter(gene_meth.loc[top, common_p], expr.loc[top, common_p], s=14, c="#4C72B0")
    ax[1].set_xlabel(f"{top} promoter methylation (beta)"); ax[1].set_ylabel(f"{top} expression (log2)")
    ax[1].set_title(f"Strongest negative correlation: {top}")
    plt.tight_layout(); fig.savefig(FIG / "methylation_expression_correlation.png", dpi=200); plt.close(fig)

    # ---- 2) differential methylation by mutation
    groups = {"IDH1_or_IDH2": (t.get("IDH1", 0) + t.get("IDH2", 0)) > 0, "DNMT3A": t["DNMT3A"] == 1}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, (name, grp) in zip(axes, groups.items()):
        d = diff_meth(beta, grp)
        d["gene"] = anno.NAME.reindex(d.probe).values
        d.sort_values("p").to_csv(TAB / f"diff_methylation_{name}.csv", index=False)
        s = d.fdr < 0.05
        print(f"{name} ({int(grp.sum())} mut vs {int((~grp).sum())} wt): {int(s.sum())} probes FDR<0.05 "
              f"(hyper {int((s & (d.delta_beta_mut_vs_wt > 0)).sum())}, hypo {int((s & (d.delta_beta_mut_vs_wt < 0)).sum())})")
        ax.scatter(d.delta_beta_mut_vs_wt[~s], -np.log10(d.p[~s]), s=4, c="#bbb")
        ax.scatter(d.delta_beta_mut_vs_wt[s], -np.log10(d.p[s]), s=5, c="#C44E52")
        ax.set_xlabel("Delta beta (mutated - wild-type)"); ax.set_ylabel("-log10 p"); ax.set_title(f"{name} (red: FDR<0.05)")
    plt.tight_layout(); fig.savefig(FIG / "differential_methylation.png", dpi=200); plt.close(fig)

    # ---- 3) survival screen on gene-level promoter methylation
    ts = t.dropna(subset=["time"])
    gm = gene_meth[ts.index]
    rows = []
    for g, v in gm.iterrows():
        v = v.dropna(); tt = ts.loc[v.index]; hi = v > v.median()
        if hi.sum() >= 10 and (~hi).sum() >= 10:
            rows.append((g, logrank_test(tt.time[hi], tt.time[~hi], tt.event[hi], tt.event[~hi]).p_value))
    sv = pd.DataFrame(rows, columns=["gene", "logrank_p"]); sv["fdr"] = bh_fdr(sv.logrank_p.values)
    sv.sort_values("logrank_p").to_csv(TAB / "methylation_survival_screen.csv", index=False)
    print(f"Methylation survival screen: {len(sv)} genes | FDR<0.05: {int((sv.fdr < 0.05).sum())}")


if __name__ == "__main__":
    main()
