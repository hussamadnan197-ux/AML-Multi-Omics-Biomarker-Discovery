"""
Penalised Cox (LASSO) risk model for overall survival with NESTED cross-validation.

Feature sets compared (to ask whether combining omics helps):
  mutations   : binary mutation status of recurrently mutated genes
  expression  : log2 expression of the N most variable genes
  combined    : both

Outer loop (repeated stratified 5-fold) estimates generalisation performance (Harrell's C-index);
the LASSO strength (alpha) is chosen ONLY on the training part of each outer fold by an inner 3-fold CV.
Out-of-fold risk scores of the combined model are split at the median for a Kaplan-Meier plot.
A final model is then fitted on all patients to list the selected features.

Needs data/raw/data_mrna_seq_v2_rsem.txt and data/processed/analysis_table.csv.
Usage: python scripts/risk_model.py
"""
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.metrics import concordance_index_censored
from sksurv.util import Surv
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
RAW, TAB, FIG = ROOT / "data" / "raw", ROOT / "results" / "tables", ROOT / "results" / "figures"
SEED, N_EXPR, MIN_MUT = 42, 300, 8
N_REPEATS, N_OUTER, N_INNER, N_ALPHAS = 3, 5, 3, 30


def load_data():
    t = pd.read_csv(ROOT / "data" / "processed" / "analysis_table.csv", index_col=0).dropna(subset=["time"])
    e = pd.read_csv(RAW / "data_mrna_seq_v2_rsem.txt", sep="\t").dropna(subset=["Hugo_Symbol"])
    e = e.drop(columns=["Entrez_Gene_Id"], errors="ignore").set_index("Hugo_Symbol")
    e = e.apply(pd.to_numeric, errors="coerce").dropna(how="all").groupby(level=0).mean()
    e.columns = [c[:12] for c in e.columns]
    e = np.log2(e.clip(lower=0) + 1)
    ids = [p for p in t.index if p in e.columns]
    t = t.loc[ids]
    meta = {"SEX", "AGE", "event", "time", "male"}
    mut = t[[c for c in t.columns if c not in meta and t[c].sum() >= MIN_MUT]].add_prefix("mut_")
    top = e[ids].var(axis=1).sort_values(ascending=False).index[:N_EXPR]
    expr = e.loc[top, ids].T.add_prefix("expr_")
    y = Surv.from_arrays(t.event.astype(bool).values, t.time.values)
    return mut, expr, y, t


def cindex(y, risk):
    return concordance_index_censored(y["event"], y["time"], risk)[0]


def fit_path(X, y, alphas=None):
    kw = dict(l1_ratio=1.0, fit_baseline_model=False, max_iter=100000)
    kw.update(dict(alphas=alphas) if alphas is not None else dict(n_alphas=N_ALPHAS, alpha_min_ratio=0.05))
    return CoxnetSurvivalAnalysis(**kw).fit(X, y)


def choose_alpha(X, y, grid, strat, seed):
    """Inner CV: alpha with best mean C-index on validation folds."""
    scores = np.zeros((N_INNER, len(grid)))
    for i, (a, b) in enumerate(StratifiedKFold(N_INNER, shuffle=True, random_state=seed).split(X, strat)):
        sc = StandardScaler().fit(X[a])
        m = fit_path(sc.transform(X[a]), y[a], grid)
        for j, al in enumerate(grid):
            scores[i, j] = cindex(y[b], m.predict(sc.transform(X[b]), alpha=al))
    return grid[np.argmax(scores.mean(0))]


def nested_cv(X, y, seed=SEED):
    strat = y["event"].astype(int)
    fold_c, oof_all = [], []
    for rep in range(N_REPEATS):
        oof = np.full(len(y), np.nan)
        for k, (tr, te) in enumerate(StratifiedKFold(N_OUTER, shuffle=True, random_state=seed + rep).split(X, strat)):
            sc0 = StandardScaler().fit(X[tr])
            grid = fit_path(sc0.transform(X[tr]), y[tr]).alphas_
            alpha = choose_alpha(X[tr], y[tr], grid, strat[tr], seed + rep * 10 + k)
            m = fit_path(sc0.transform(X[tr]), y[tr], grid)
            oof[te] = m.predict(sc0.transform(X[te]), alpha=alpha)
            fold_c.append(cindex(y[te], oof[te]))
        oof_all.append(oof)
    return np.array(fold_c), np.mean(oof_all, axis=0)


def main():
    FIG.mkdir(parents=True, exist_ok=True); TAB.mkdir(parents=True, exist_ok=True)
    mut, expr, y, t = load_data()
    sets = {"mutations": mut, "expression": expr, "combined": pd.concat([mut, expr], axis=1)}
    print(f"{len(t)} patients, {int(y['event'].sum())} deaths | features: mut={mut.shape[1]}, expr={expr.shape[1]}")

    rows, oof_combined = [], None
    for name, df in sets.items():
        fc, oof = nested_cv(df.values.astype(float), y)
        rows.append(dict(model=name, n_features=df.shape[1], mean_cindex=fc.mean(), sd_cindex=fc.std(),
                         ci_low=np.percentile(fc, 2.5), ci_high=np.percentile(fc, 97.5), n_folds=len(fc)))
        print(f"{name:11s} C-index = {fc.mean():.3f} +/- {fc.std():.3f}  (n features {df.shape[1]})")
        if name == "combined": oof_combined = oof
    pd.DataFrame(rows).to_csv(TAB / "risk_model_cv_performance.csv", index=False)

    # Kaplan-Meier on out-of-fold risk scores (no patient is scored by a model that saw it)
    hi = oof_combined > np.median(oof_combined)
    p = logrank_test(t.time[hi], t.time[~hi], t.event[hi], t.event[~hi]).p_value
    fig, ax = plt.subplots(figsize=(5.8, 4.2))
    for flag, lab, col in [(False, "Low risk", "#4C72B0"), (True, "High risk", "#C44E52")]:
        KaplanMeierFitter().fit(t.time[hi == flag], t.event[hi == flag], label=f"{lab} (n={int((hi == flag).sum())})") \
            .plot_survival_function(ax=ax, ci_show=False, color=col, show_censors=True)
    ax.set_title(f"Out-of-fold risk score, combined model (log-rank p = {p:.2g})")
    ax.set_xlabel("Months"); ax.set_ylabel("Overall survival")
    plt.tight_layout(); fig.savefig(FIG / "risk_model_km.png", dpi=200); plt.close(fig)
    print(f"Out-of-fold high vs low risk log-rank p = {p:.3g}")

    # final model on all patients: alpha from 5-fold CV, then list non-zero coefficients
    X = sets["combined"].values.astype(float); strat = y["event"].astype(int)
    sc = StandardScaler().fit(X)
    grid = fit_path(sc.transform(X), y).alphas_
    alpha = choose_alpha(X, y, grid, strat, SEED)
    m = fit_path(sc.transform(X), y, grid)
    coef = pd.Series(m.coef_[:, list(grid).index(alpha)], index=sets["combined"].columns)
    sel = coef[coef != 0].sort_values()
    sel.rename("coefficient_per_SD").to_csv(TAB / "risk_model_selected_features.csv")
    print(f"Final model: alpha={alpha:.4f}, {len(sel)} features selected")
    print(sel.round(3).to_string())
    if len(sel):
        fig, ax = plt.subplots(figsize=(6, max(2.5, 0.28 * len(sel))))
        ax.barh(sel.index, sel.values, color=["#C44E52" if v > 0 else "#4C72B0" for v in sel.values])
        ax.axvline(0, c="k", lw=.8); ax.set_xlabel("LASSO-Cox coefficient (per SD)  |  red = higher risk")
        plt.tight_layout(); fig.savefig(FIG / "risk_model_coefficients.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
