"""Cohort characterisation: sex, vital status, follow-up. Run after data_acquisition.py."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FIG, TAB = ROOT / "results" / "figures", ROOT / "results" / "tables"


def main():
    FIG.mkdir(parents=True, exist_ok=True); TAB.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(ROOT / "data" / "processed" / "analysis_table.csv", index_col=0)
    ok = t.dropna(subset=["time"])

    summary = pd.Series({
        "patients_total": len(t),
        "patients_with_survival_time": len(ok),
        "male": int((t.SEX == "Male").sum()),
        "female": int((t.SEX == "Female").sum()),
        "deaths": int(ok.event.sum()),
        "censored": int((ok.event == 0).sum()),
        "median_followup_months_all": round(ok.time.median(), 1),
        "age_available": int(t.AGE.notna().sum()),
    })
    summary.to_csv(TAB / "cohort_summary.csv", header=["value"])
    print(summary.to_string())

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    t.SEX.value_counts().plot.bar(ax=ax[0], color=["#4C72B0", "#DD8452"]); ax[0].set_title("Sex")
    ok.event.map({1: "Deceased", 0: "Living"}).value_counts().plot.bar(ax=ax[1], color=["#C44E52", "#55A868"])
    ax[1].set_title("Vital status")
    ax[2].hist(ok.time, bins=25, color="#8172B3"); ax[2].set_title("Overall survival time"); ax[2].set_xlabel("Months")
    for a in ax[:2]: a.tick_params(axis="x", rotation=0)
    plt.tight_layout(); fig.savefig(FIG / "cohort_overview.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
