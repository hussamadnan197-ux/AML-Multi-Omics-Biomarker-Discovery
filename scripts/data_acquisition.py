"""
data_acquisition.py
Load the raw TCGA-LAML (PanCancer Atlas) files downloaded from cBioPortal
and build clean analysis tables.

HOW TO GET THE DATA (once):
  1. Open https://www.cbioportal.org/datasets
  2. Download "Acute Myeloid Leukemia (TCGA, PanCancer Atlas)"  (laml_tcga_pan_can_atlas_2018)
  3. Extract the archive and copy these files into  data/raw/ :
       data_clinical_patient.txt
       data_clinical_sample.txt
       data_mutations.txt
       data_mrna_seq_v2_rsem.txt      (needed only for expression_analysis.py)

Run:  python scripts/data_acquisition.py
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"

# Variant classes that do NOT change the protein (excluded from "mutated" status)
NON_CODING = {"Silent", "Intron", "RNA", "3'UTR", "5'UTR", "3'Flank", "5'Flank",
              "IGR", "Splice_Region"}


def load_clinical() -> pd.DataFrame:
    """Patient-level table with overall survival (OS) endpoints."""
    pat = pd.read_csv(RAW / "data_clinical_patient.txt", sep="\t", comment="#")
    df = pat[["PATIENT_ID", "SEX", "AGE", "OS_STATUS", "OS_MONTHS"]].copy()
    df["event"] = df["OS_STATUS"].str.startswith("1").astype(int)   # 1 = deceased
    df["time"] = pd.to_numeric(df["OS_MONTHS"], errors="coerce")
    df["male"] = (df["SEX"] == "Male").astype(int)
    return df.drop(columns=["OS_STATUS", "OS_MONTHS"])


def load_mutation_matrix(min_patients: int = 5) -> pd.DataFrame:
    """Binary patient x gene matrix (1 = at least one protein-altering mutation)."""
    mut = pd.read_csv(RAW / "data_mutations.txt", sep="\t", low_memory=False)
    mut["PATIENT_ID"] = mut["Tumor_Sample_Barcode"].str[:12]
    mut = mut[~mut["Variant_Classification"].isin(NON_CODING)]
    mat = (mut.groupby(["PATIENT_ID", "Hugo_Symbol"]).size().unstack(fill_value=0) > 0).astype(int)
    return mat.loc[:, mat.sum() >= min_patients]


def build_tables() -> pd.DataFrame:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    clin = load_clinical().set_index("PATIENT_ID")
    mut = load_mutation_matrix()
    mut = mut.reindex(clin.index, fill_value=0)       # patients without calls -> 0
    table = clin.join(mut)
    table.to_csv(PROCESSED / "analysis_table.csv")
    return table


if __name__ == "__main__":
    t = build_tables()
    usable = t["time"].notna().sum()
    print(f"Patients: {len(t)} | with survival time: {usable} | deaths: {int(t.loc[t.time.notna(), 'event'].sum())}")
    print(f"Genes mutated in >=5 patients: {t.shape[1] - 5}")
    print(f"Saved -> {PROCESSED / 'analysis_table.csv'}")
