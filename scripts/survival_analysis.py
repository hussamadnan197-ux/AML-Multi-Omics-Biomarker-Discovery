"""
Kaplan-Meier, log-rank and Cox regression of overall survival vs. somatic mutations.
Run after data_acquisition.py.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

ROOT = Path(__file__).resolve().parents[1]
FIG, TAB = ROOT / "results" / "figures", ROOT / "results" / "tables"
MIN_MUT = 8                      # minimum mutated patients to test a gene
HIGHLIGHT = ["FLT3", "NPM1", "DNMT3A", "TP53", "RUNX1", "IDH1", "IDH2"]


def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float); n = len(p)
    order = np.argsort(p); ranked = p[order] * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n); out[order] = np.minimum(adj, 1)
    return out


def km_plot(df, gene, ax):
    kmf = KaplanMeierFitter()
    for val, lab, col in [(0, "wild-type", "#4C72B0"), (1, "mutated", "#C44E52")]:
        d = df[df[gene] == val]
        kmf.fit(d.time, d.event, label=f"{lab} (n={len(d)})")
        kmf.plot_survival_function(ax=ax, ci_show=False, color=col, show_censors=True)
    a, b = df[df[gene] == 1], df[df[gene] == 0]
    p = logrank_test(a.time, b.time, a.event, b.event).p_value
    ax.set_title(f"{gene}  (log-rank p = {p:.3g})"); ax.set_xlabel("Months"); ax.set_ylabel("Overall survival")
    return p


def main():
    FIG.mkdir(parents=True, exist_ok=True); TAB.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(ROOT / "data" / "processed" / "analysis_table.csv", index_col=0).dropna(subset=["time"])
    genes = [c for c in t.columns if c not in {"SEX", "AGE", "event", "time", "male"}]
    genes = [g for g in genes if t[g].sum() >= MIN_MUT and (len(t) - t[g].sum()) >= MIN_MUT]

    # overall KM
    fig, ax = plt.subplots(figsize=(5.5, 4))
    KaplanMeierFitter().fit(t.time, t.event, label=f"All patients (n={len(t)})").plot_survival_function(ax=ax, color="#333")
    ax.set_xlabel("Months"); ax.set_ylabel("Overall survival"); ax.set_title("TCGA-LAML overall survival")
    plt.tight_layout(); fig.savefig(FIG / "km_overall.png", dpi=200); plt.close(fig)

    # univariate screen: log-rank + Cox per gene, adjusted for sex
    rows = []
    for g in genes:
        a, b = t[t[g] == 1], t[t[g] == 0]
        lr = logrank_test(a.time, b.time, a.event, b.event).p_value
        cph = CoxPHFitter().fit(t[["time", "event", g, "male"]], "time", "event")
        s = cph.summary.loc[g]
        rows.append(dict(gene=g, n_mutated=len(a), logrank_p=lr, HR=s["exp(coef)"],
                         HR_lower=s["exp(coef) lower 95%"], HR_upper=s["exp(coef) upper 95%"], cox_p=s["p"]))
    res = pd.DataFrame(rows)
    res["logrank_fdr"] = bh_fdr(res.logrank_p.values); res["cox_fdr"] = bh_fdr(res.cox_p.values)
    res = res.sort_values("cox_p"); res.to_csv(TAB / "gene_survival_screen.csv", index=False)
    print(f"Genes tested: {len(res)}\n", res.head(10).round(4).to_string(index=False))

    # KM panels for highlighted genes that were testable
    hl = [g for g in HIGHLIGHT if g in genes]
    fig, axes = plt.subplots(2, 4, figsize=(18, 8)); axes = axes.ravel()
    for ax, g in zip(axes, hl): km_plot(t, g, ax)
    for ax in axes[len(hl):]: ax.axis("off")
    plt.tight_layout(); fig.savefig(FIG / "km_key_genes.png", dpi=200); plt.close(fig)

    # multivariable Cox with key genes + sex
    mv_genes = [g for g in ["FLT3", "NPM1", "DNMT3A", "TP53", "RUNX1", "IDH1", "IDH2"] if g in genes]
    cph = CoxPHFitter().fit(t[["time", "event", "male"] + mv_genes], "time", "event")
    cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].to_csv(TAB / "cox_multivariable.csv")
    print("\nMultivariable Cox (concordance = %.3f)" % cph.concordance_index_)
    print(cph.summary[["exp(coef)", "p"]].round(4).to_string())
    # proportional-hazards check
    try:
        from lifelines.statistics import proportional_hazard_test
        ph = proportional_hazard_test(cph, t[["time", "event", "male"] + mv_genes], time_transform="rank")
        ph.summary.to_csv(TAB / "cox_ph_assumption_test.csv")
    except Exception as e:                                   # pragma: no cover
        print("PH test skipped:", e)

    # forest plot
    s = cph.summary.sort_values("exp(coef)")
    fig, ax = plt.subplots(figsize=(6, 4))
    y = np.arange(len(s))
    ax.errorbar(s["exp(coef)"], y, xerr=[s["exp(coef)"] - s["exp(coef) lower 95%"], s["exp(coef) upper 95%"] - s["exp(coef)"]],
                fmt="o", color="#333", capsize=3)
    ax.axvline(1, ls="--", color="grey"); ax.set_yticks(y); ax.set_yticklabels(s.index); ax.set_xscale("log")
    ax.set_xlabel("Hazard ratio (95% CI)"); ax.set_title("Multivariable Cox model")
    plt.tight_layout(); fig.savefig(FIG / "cox_forest_plot.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
