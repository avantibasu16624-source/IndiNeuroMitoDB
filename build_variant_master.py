import csv
import re
from collections import defaultdict

INPUT_CSV = "AUDITED_indian_neuro_mtdna_queue.csv"
OUTPUT_CSV = "MASTER_Indian_Neuro_mtDNA_Database.csv"

# Complete rCRS (NC_012920.1) Mitochondrial Gene & Locus Map
RCRS_GENES = [
    (1, 576, "MT-DLOOP1", "Control Region (HVS-I/II/III)"),
    (577, 647, "MT-TF", "tRNA-Phe"),
    (648, 1601, "MT-RNR1", "12S rRNA"),
    (1602, 1670, "MT-TV", "tRNA-Val"),
    (1671, 3229, "MT-RNR2", "16S rRNA"),
    (3230, 3304, "MT-TL1", "tRNA-Leu(UUR)"),
    (3307, 4262, "MT-ND1", "Complex I (NADH dehydrogenase 1)"),
    (4263, 4331, "MT-TI", "tRNA-Ile"),
    (4329, 4400, "MT-TQ", "tRNA-Gln"),
    (4402, 4469, "MT-TM", "tRNA-Met"),
    (4470, 5511, "MT-ND2", "Complex I (NADH dehydrogenase 2)"),
    (5512, 5579, "MT-TW", "tRNA-Trp"),
    (5587, 5655, "MT-TA", "tRNA-Ala"),
    (5657, 5729, "MT-TN", "tRNA-Asn"),
    (5761, 5826, "MT-TC", "tRNA-Cys"),
    (5826, 5891, "MT-TY", "tRNA-Tyr"),
    (5904, 7445, "MT-CO1", "Complex IV (Cytochrome c oxidase I)"),
    (7446, 7514, "MT-TS1", "tRNA-Ser(UCN)"),
    (7518, 7585, "MT-TD", "tRNA-Asp"),
    (7586, 8269, "MT-CO2", "Complex IV (Cytochrome c oxidase II)"),
    (8295, 8364, "MT-TK", "tRNA-Lys"),
    (8366, 8572, "MT-ATP8", "Complex V (ATP synthase 8)"),
    (8527, 9207, "MT-ATP6", "Complex V (ATP synthase 6)"),
    (9207, 9990, "MT-CO3", "Complex IV (Cytochrome c oxidase III)"),
    (9991, 10058, "MT-TG", "tRNA-Gly"),
    (10059, 10404, "MT-ND3", "Complex I (NADH dehydrogenase 3)"),
    (10405, 10469, "MT-TR", "tRNA-Arg"),
    (10470, 10766, "MT-ND4L", "Complex I (NADH dehydrogenase 4L)"),
    (10760, 12137, "MT-ND4", "Complex I (NADH dehydrogenase 4)"),
    (12138, 12206, "MT-TH", "tRNA-His"),
    (12207, 12265, "MT-TS2", "tRNA-Ser(AGY)"),
    (12266, 12336, "MT-TL2", "tRNA-Leu(CUN)"),
    (12337, 14148, "MT-ND5", "Complex I (NADH dehydrogenase 5)"),
    (14149, 14673, "MT-ND6", "Complex I (NADH dehydrogenase 6)"),
    (14674, 14742, "MT-TE", "tRNA-Glu"),
    (14747, 15887, "MT-CYB", "Complex III (Cytochrome b)"),
    (15888, 15953, "MT-TT", "tRNA-Thr"),
    (15956, 16023, "MT-TP", "tRNA-Pro"),
    (16024, 16569, "MT-DLOOP2", "Control Region (HVS-I)")
]

def map_rcrs_locus(pos):
    if pos < 1 or pos > 16569:
        return "Invalid Position (>16569)", "Check Regex Artifact"
    matches = [(g, desc) for start, end, g, desc in RCRS_GENES if start <= pos <= end]
    if matches:
        genes = "/".join(m[0] for m in matches)
        descs = "/".join(m[1] for m in matches)
        return genes, descs
    return "Non-coding Spacer", "Intergenic"

def parse_variant_parts(hgvs):
    m = re.match(r'^m\.(\d+)([ACGT]+)>([ACGT]+)$', hgvs)
    if m:
        return int(m.group(1)), m.group(2), m.group(3), "SNV"
    m_indel = re.match(r'^m\.(\d+)(del|ins|dup)([ACGT]*)$', hgvs)
    if m_indel:
        return int(m_indel.group(1)), m_indel.group(3) or "Ref", m_indel.group(2).upper(), "Indel"
    return None, "", "", "Other"

with open(INPUT_CSV, mode="r", encoding="utf-8") as infile:
    rows = list(csv.DictReader(infile))

variant_db = defaultdict(lambda: {
    "PMIDs": set(),
    "Years": set(),
    "Phenotypes": set(),
    "Sample_Sizes": set(),
    "Cohort_Confidence": set(),
    "Paper_Titles": set()
})

for row in rows:
    if not row["Priority_Tier"].startswith("1"):
        continue
    raw_vars = row.get("Normalized_Variants_rCRS", "")
    if not raw_vars:
        continue

    for var in [v.strip() for v in raw_vars.split(";") if v.strip()]:
        pos, ref, alt, vtype = parse_variant_parts(var)
        # Filter out obvious regex false positives (positions outside 1..16569)
        if pos is None or pos < 1 or pos > 16569:
            continue

        entry = variant_db[var]
        entry["PMIDs"].add(row["PMID"])
        entry["Years"].add(row["Year"])
        if row["Auto_Detected_Phenotypes"] != "Unspecified / Other":
            entry["Phenotypes"].update(p.strip() for p in row["Auto_Detected_Phenotypes"].split(";"))
        if row["Candidate_Sample_Sizes"]:
            entry["Sample_Sizes"].add(row["Candidate_Sample_Sizes"])
        entry["Cohort_Confidence"].add(row["Indian_Cohort_Confidence"].split(" ")[0])
        entry["Paper_Titles"].add(row["Title"][:80] + "...")

master_rows = []
for var, data in variant_db.items():
    pos, ref, alt, vtype = parse_variant_parts(var)
    gene, locus_desc = map_rcrs_locus(pos)
    master_rows.append({
        "HGVS_rCRS": var,
        "Position_rCRS": pos,
        "Ref": ref,
        "Alt": alt,
        "Variant_Type": vtype,
        "Gene_Symbol": gene,
        "Locus_Function": locus_desc,
        "Indian_Study_Count": len(data["PMIDs"]),
        "Reported_Phenotypes": "; ".join(sorted(data["Phenotypes"])) or "Verify from Paper",
        "Supporting_PMIDs": "; ".join(sorted(data["PMIDs"])),
        "Cohort_Confidence": "/".join(sorted(data["Cohort_Confidence"])),
        "Candidate_Sample_Info": " | ".join(sorted(data["Sample_Sizes"])),
        "Indian_Haplogroup_Background": "",
        "Heteroplasmy_Range_Tissue": "",
        "ClinGen_MT_Classification": "Pending Curation",
        "Example_Title": next(iter(data["Paper_Titles"]))
    })

# Sort by genomic position (1 to 16569)
master_rows.sort(key=lambda r: r["Position_rCRS"])

fieldnames = list(master_rows[0].keys()) if master_rows else []
with open(OUTPUT_CSV, mode="w", newline="", encoding="utf-8") as outfile:
    writer = csv.DictWriter(outfile, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(master_rows)

print(f"Done! Created MASTER_Indian_Neuro_mtDNA_Database.csv with {len(master_rows)} unique rCRS-mapped variants!")
