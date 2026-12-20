import csv
import re

INPUT_CSV = "FINAL_indian_neuro_mtdna_curation_queue.csv"
OUTPUT_CSV = "AUDITED_indian_neuro_mtdna_queue.csv"

INDIAN_CONTEXT_TERMS = [
    r"\bindian\b", r"\bindia\b", r"\bsouth india\b", r"\bnorth india\b",
    r"\bkerala\b", r"\btamil nadu\b", r"\bkarnataka\b", r"\bandhra\b", r"\btelangana\b",
    r"\bmaharashtra\b", r"\bwest bengal\b", r"\bkolkata\b", r"\bchennai\b", r"\bbangalore\b",
    r"\bbengaluru\b", r"\bhyderabad\b", r"\bdelhi\b", r"\bmumbai\b", r"\blucknow\b",
    r"\bdravidian\b", r"\bindo-european\b", r"\btribal\b", r"\bcaste\b"
]

PHENOTYPE_MAP = {
    "LHON": [r"\blhon\b", r"\bleber hereditary optic\b", r"\boptic neuropathy\b"],
    "MELAS": [r"\bmelas\b", r"\blactic acidosis\b", r"\bstroke-like\b"],
    "MERRF": [r"\bmerrf\b", r"\bmyoclonic epilepsy\b"],
    "Leigh Syndrome": [r"\bleigh\b", r"\bsubacute necrotizing\b"],
    "CPEO / KSS": [r"\bcpeo\b", r"\bkearns-sayre\b", r"\bophthalmoplegia\b"],
    "NARP": [r"\bnarp\b"],
    "Parkinson's": [r"\bparkinson\b"],
    "Alzheimer's": [r"\balzheimer\b", r"\bdementia\b"],
    "ALS": [r"\bamyotrophic lateral sclerosis\b", r"\bals\b"],
    "Ataxia": [r"\bataxia\b", r"\bspinocerebellar\b"],
    "Epilepsy / Encephalopathy": [r"\bepilepsy\b", r"\bencephalopathy\b", r"\bseizure\b"],
    "Mitochondrial Myopathy": [r"\bmyopathy\b", r"\bmitochondrial disease\b"]
}

PATIENT_EVIDENCE_TERMS = [
    r"\bpatient[s]?\b", r"\bcase[s]?\b", r"\bproband\b", r"\bpedigree\b",
    r"\bcohort\b", r"\bheteroplasmy\b", r"\bhomoplasmy\b", r"\bsequenc(?:ed|ing)\b",
    r"\bmutation[s]?\b", r"\bvariant[s]?\b", r"\bhaplogroup\b", r"\bcontrol[s]?\b"
]

SAMPLE_SIZE_PATTERN = re.compile(
    r'\b(\d{1,4}\s+(?:unrelated\s+)?(?:indian\s+)?(?:patients|cases|controls|subjects|individuals|families|probands|samples))\b',
    re.IGNORECASE
)

with open(INPUT_CSV, mode="r", encoding="utf-8") as infile:
    rows = list(csv.DictReader(infile))

for row in rows:
    text = f"{row['Title']} {row['Abstract']}".lower()

    # 1. Check Indian patient context
    india_hits = sum(1 for pat in INDIAN_CONTEXT_TERMS if re.search(pat, text))
    if india_hits >= 2:
        row["Indian_Cohort_Confidence"] = "High (Explicit Indian cohort/region)"
    elif india_hits == 1:
        row["Indian_Cohort_Confidence"] = "Medium (Mentions India/Indian)"
    else:
        row["Indian_Cohort_Confidence"] = "Low (Affiliation only - verify!)"

    # 2. Auto-detect phenotypes
    detected_phenos = [
        pheno for pheno, patterns in PHENOTYPE_MAP.items()
        if any(re.search(p, text) for p in patterns)
    ]
    row["Auto_Detected_Phenotypes"] = "; ".join(detected_phenos) if detected_phenos else "Unspecified / Other"

    # 3. Extract candidate sample sizes
    sample_matches = list(dict.fromkeys(m.strip() for m in SAMPLE_SIZE_PATTERN.findall(text)))
    row["Candidate_Sample_Sizes"] = "; ".join(sample_matches[:4])

    # 4. Audit Tier 2 & Rescue False-Negative Tier 3 ("case report and review")
    patient_score = sum(1 for pat in PATIENT_EVIDENCE_TERMS if re.search(pat, text))
    is_case_with_review = ("case report" in text or "proband" in text or "patient" in text) and "review" in text

    if row["Priority_Tier"].startswith("3") and is_case_with_review and patient_score >= 3:
        row["Audit_Action"] = "RESCUED TO TIER 2 (Case Report + Review)"
        row["Priority_Tier"] = "2 - Medium (Rescued Case Report)"
    elif row["Priority_Tier"].startswith("1"):
        row["Audit_Action"] = "KEEP - Verify Variant & Phenotype"
    elif row["Priority_Tier"].startswith("2") and patient_score >= 4:
        row["Audit_Action"] = "HIGH-VALUE TIER 2 (Download PDF - Likely Table Variants)"
    elif row["Priority_Tier"].startswith("2"):
        row["Audit_Action"] = "LOW-VALUE TIER 2 (Weak sequencing evidence)"
    else:
        row["Audit_Action"] = "SKIP (Confirmed Review/Animal Model)"

# Sort by Priority Tier, then by Indian Cohort Confidence
rows.sort(key=lambda r: (r["Priority_Tier"], r["Indian_Cohort_Confidence"]))

fieldnames = [
    "Priority_Tier", "Audit_Action", "Indian_Cohort_Confidence", "Auto_Detected_Phenotypes",
    "Candidate_Sample_Sizes", "Normalized_Variants_rCRS", "PMID", "PMCID", "Year",
    "Title", "DOI_Link", "Phenotype_Assigned", "Indian_Cohort_Size", "Journal", "Abstract", "Curation_Status"
]

with open(OUTPUT_CSV, mode="w", newline="", encoding="utf-8") as outfile:
    writer = csv.DictWriter(outfile, fieldnames=fieldnames, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)

print("=== AUTOMATED AUDIT SUMMARY ===")
for action in sorted(set(r["Audit_Action"] for r in rows)):
    count = sum(1 for r in rows if r["Audit_Action"] == action)
    print(f"{action}: {count}")
