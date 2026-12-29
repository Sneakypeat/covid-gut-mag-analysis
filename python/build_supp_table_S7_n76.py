#!/usr/bin/env python3
"""Donor and sample characteristics, patients and controls: three sheets of Supplementary Table S1.

Run after build_supp_tables_n76.py, which writes the rest of Supplementary Table S1. This
script adds Donor_summary, Donor_characteristics and Donor_notes directly after the Cover
sheet and lists them on it; rerunning it replaces those sheets rather than duplicating them.

Patient fields are those released by the tissue bank (Clinical_metadata_COVID.xlsx).
Control fields are those in the source studies: age, sex and BMI exist only for the
22 PREDICT 1 donors (control_expansion/UK_healthy_22_AsnicarF2021.csv).
Bank sample IDs, barcodes, flowcells, exact dates and the free-text notes column are
not carried into this public table; collection is given by year and month.
"""
import os
import pandas as pd
from openpyxl import load_workbook

BASE = os.environ.get("COVID_MAG_BASE", os.getcwd())
N76 = os.path.join(BASE, "result2/n76")
OUT = os.path.join(N76, "supp_tables", "Supplementary_Table_S1_Cohort_sequencing_and_robustness.xlsx")
SHEETS = ["Donor_summary", "Donor_characteristics", "Donor_notes"]
NR = "not recorded"

pat = pd.read_excel(os.path.join(N76, "supp_tables/Clinical_metadata_COVID.xlsx"))
assert len(pat) == 38, len(pat)
patients = pd.DataFrame({
    "Sequencing sample ID": pat["Our sequencing sample ID"],
    "Group": "Patient",
    "Source": "Arden Tissue Bank (PRJNA1457742)",
    "Collection (year-month)": pd.to_datetime(pat["Sample collection date"]).dt.strftime("%Y-%m"),
    "Age (years)": pat["Age (years)"],
    "Sex": pat["Sex"],
    "BMI (kg/m2)": pat["BMI (kg/m2)"],
    "Height (cm)": pat["Height (cm)"],
    "Weight (kg)": pat["Weight (kg)"],
    "Comorbidities": pat["Comorbidities"],
    "Setting at sampling": pat["Ward or ICU at sampling"].replace({"GP": "General practitioner"}),
    "Days from symptom onset to stool collection": pat["Days from symptom onset to stool collection"],
    "Vaccination status at sampling": pat["Vaccination status at sampling"],
})
for c in patients.columns[4:]:
    patients[c] = patients[c].fillna(NR)

audit = pd.read_csv(os.path.join(N76, "supp_fig/tables/SuppFig4_sequencing_audit_n76.csv"))
ctl = audit[audit["Group"] == "Control"].copy()
pr = pd.read_csv(os.path.join(BASE, "control_expansion/UK_healthy_22_AsnicarF2021.csv"))
pr = pr.set_index("subject_id")
year = {"PRJEB7949": "2012", "PRJEB7331": "2013", "PRJEB39223": "2018-2019"}
name = {"PRJEB7949": "Cardiff University", "PRJEB7331": "Wellcome Trust Sanger Institute",
        "PRJEB39223": "ZOE PREDICT 1 (UK arm)"}
rows = []
for _, r in ctl.sort_values(["source", "donor"]).iterrows():
    p = r["donor"] in pr.index
    rows.append({
        "Sequencing sample ID": r["donor"], "Group": "Control",
        "Source": "%s (%s)" % (name[r["source"]], r["source"]),
        "Collection (year-month)": year[r["source"]] + " (year only)",
        "Age (years)": int(pr.loc[r["donor"], "age"]) if p else NR,
        "Sex": {"female": "F", "male": "M"}[pr.loc[r["donor"], "gender"]] if p else NR,
        "BMI (kg/m2)": round(float(pr.loc[r["donor"], "BMI"]), 1) if p else NR,
        "Height (cm)": NR, "Weight (kg)": NR, "Comorbidities": NR,
        "Setting at sampling": "Community (healthy volunteer)" if p else NR,
        "Days from symptom onset to stool collection": "not applicable",
        "Vaccination status at sampling": "not applicable (pre-pandemic)",
    })
controls = pd.DataFrame(rows)
assert len(controls) == 38, len(controls)
per_donor = pd.concat([patients, controls], ignore_index=True)

def num(s):
    return pd.to_numeric(s, errors="coerce")

def summ(df, label):
    a, b = num(df["Age (years)"]), num(df["BMI (kg/m2)"])
    return {"Group": label, "Donors": len(df),
            "Age, median (range)": "%g (%g-%g)" % (a.median(), a.min(), a.max()) if a.notna().any() else NR,
            "Age recorded": int(a.notna().sum()),
            "Female / male": "%d / %d" % ((df["Sex"] == "F").sum(), (df["Sex"] == "M").sum()),
            "Sex recorded": int(df["Sex"].isin(["F", "M"]).sum()),
            "BMI recorded": int(b.notna().sum()),
            "Ward / ICU / community": "%d / %d / %d" % (
                (df["Setting at sampling"] == "Ward").sum(), (df["Setting at sampling"] == "ICU").sum(),
                df["Setting at sampling"].isin(["General practitioner", "Community (healthy volunteer)"]).sum())}

summary = pd.DataFrame([summ(patients, "Patients"), summ(controls, "All controls"),
                        summ(controls[controls["Source"].str.contains("PRJEB39223")], "Controls, PREDICT 1"),
                        summ(controls[~controls["Source"].str.contains("PRJEB39223")], "Controls, Sanger and Cardiff")])
notes = pd.DataFrame({"Note": [
    "Patient fields were released by the tissue bank. A field the bank does not hold is marked 'not recorded'.",
    "Samples were frozen at -80 C within one hour of receipt at the tissue bank under its standard operating procedure.",
    "COVID-19 severity, antibiotic exposure and other medication are not recorded for the patients.",
    "Control age, sex and BMI exist only for the 22 PREDICT 1 donors (curatedMetagenomicData, AsnicarF_2021). The 16 Sanger and Cardiff donors have no donor metadata in their ENA records.",
    "Sequencing sample IDs match the donor column of the Donor_depth sheet.",
]})
SRC = "supp_tables/Clinical_metadata_COVID.xlsx; control_expansion/UK_healthy_22_AsnicarF2021.csv"
cover_rows = [
    ("Donor_summary", "Donor and sample characteristics, summary by group", SRC, summary),
    ("Donor_characteristics", "Donor and sample characteristics of all 76 donors", SRC, per_donor),
    ("Donor_notes", "Sources and availability of donor characteristics", "build_supp_table_S7_n76.py", notes)]

if not os.path.exists(OUT):
    raise SystemExit("Run build_supp_tables_n76.py first: %s is missing" % OUT)
with pd.ExcelWriter(OUT, engine="openpyxl", mode="a", if_sheet_exists="replace") as xl:
    summary.to_excel(xl, sheet_name="Donor_summary", index=False)
    per_donor.to_excel(xl, sheet_name="Donor_characteristics", index=False)
    notes.to_excel(xl, sheet_name="Donor_notes", index=False)

wb = load_workbook(OUT)
assert wb.sheetnames[0] == "Cover", wb.sheetnames
rest = [ws for ws in wb.worksheets if ws.title not in ["Cover"] + SHEETS]
wb._sheets = [wb["Cover"]] + [wb[n] for n in SHEETS] + rest
cov = wb["Cover"]
assert [c.value for c in cov[1]][:5] == ["Sheet", "Contents", "Source file", "Rows", "Columns"]
for r in range(cov.max_row, 1, -1):
    if cov.cell(r, 1).value in SHEETS:
        cov.delete_rows(r)
cov.insert_rows(2, amount=len(cover_rows))
for k, (sheet, desc, src, df) in enumerate(cover_rows, 2):
    for col, val in enumerate([sheet, desc, src, len(df), df.shape[1]], 1):
        cov.cell(k, col, val)
wb.active = 0
wb.save(OUT)
print(summary.to_string()); print(OUT, wb.sheetnames)
