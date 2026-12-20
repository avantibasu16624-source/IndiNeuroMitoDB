import csv
import gzip
import os
import re

INPUT_DB = "FINAL_PUBLICATION_Indian_Neuro_mtDNA_DB.csv"
RELEASE_CSV = "IndiNeuroMitoDB_v1.0_RELEASE.csv"

MMND_VARIANTS = [
    ("m.1243T>C", "MT-RNR1", "rRNA", "Haplogroup W / L0 / C4c1 marker",
     "PMID 23419391: Observed in 2/45 (4.4%) South Indian MMND patients (haplogroup W6) vs 4/300 (1.3%) controls; reported with hearing impairment."),
    ("m.1291T>C", "MT-RNR1", "rRNA", "Haplogroup L1c1b marker (H2a2a in patient)",
     "PMID 23419391: Observed in 1/45 (2.2%) South Indian MMND patients (F29, haplogroup H2a2a) vs 0/300 controls; reported with hearing impairment."),
    ("m.1453A>G", "MT-RNR1", "rRNA", "Haplogroup M2b defining marker",
     "PMID 23419391: Observed in 1/45 (2.2%) South Indian MMND patients (F12, haplogroup M2b1b) vs 2/300 (0.67%) controls; possible deafness modifier."),
    ("m.4454T>C", "MT-TM", "tRNA", "Haplogroup M5a2 / J1c2b marker",
     "PMID 23419391: Observed in 3/45 (6.7%) South Indian MMND families (F8, F23, F33; haplogroup M5a2a1) vs 5/300 (1.6%) controls."),
    ("m.5460G>A", "MT-ND2", "Protein-Coding", "Macro-haplogroup M / W / U / R recurrent marker",
     "PMID 23419391: p.Ala331Thr; observed in 3/45 (6.7%) South Indian MMND families (F1, F34, F39; W6/M52a) vs 14/300 (4.7%) controls."),
    ("m.5843A>G", "MT-TY", "tRNA", "Haplogroup Q marker (R6a in patient)",
     "PMID 23419391: Observed in 1/45 (2.2%) South Indian MMND patients (F15, haplogroup R6a) vs 0/300 controls."),
    ("m.6267G>A", "MT-CO1", "Protein-Coding", "Haplogroup M38 / L1 / H1 marker",
     "PMID 23419391: p.Ala122Thr; observed in 1/45 (2.2%) South Indian MMND patients (F20, haplogroup M38a) vs 3/300 (1.0%) controls."),
    ("m.8701A>G", "MT-ATP6", "Protein-Coding", "Macro-haplogroup M defining marker",
     "PMID 23419391: p.Thr59Ala; observed in 19/45 (42.2%) South Indian MMND patients vs 143/300 (47.6%) controls (common M lineage marker)."),
    ("m.10398A>G", "MT-ND3", "Protein-Coding", "Macro-haplogroup M / N1 / J / K marker",
     "PMID 23419391: p.Thr114Ala; observed in 18/45 (40.0%) South Indian MMND patients vs 154/300 (51.3%) controls."),
    ("m.12308A>G", "MT-TL2", "tRNA", "Macro-haplogroup U defining marker",
     "PMID 23419391: Observed in 7/45 (15.6%) South Indian MMND patients (haplogroup U) vs 40/300 (13.3%) controls."),
    ("m.13708G>A", "MT-ND5", "Protein-Coding", "Haplogroup J / M / R sub-lineage marker",
     "PMID 23419391: Observed in 2/45 (4.4%) South Indian MMND families (F12 M2b1b, F27 R5a1a) vs 5/300 (1.6%) controls."),
    ("m.15497G>A", "MT-CYB", "Protein-Coding", "Haplogroup G / U5 / R7a marker",
     "PMID 23419391: p.Gly251Ser; observed in 1/45 (2.2%) South Indian MMND patients (F35, haplogroup M42b1) vs 0/300 controls."),
    ("m.15924A>G", "MT-TT", "tRNA", "Recurrent M / U / R / N marker",
     "PMID 23419391: Observed in 1/45 (2.2%) South Indian MMND patients (haplogroup M35a2) vs 6/300 (2.0%) controls."),
    ("m.3533C>T", "MT-ND1", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Thr76Ile in South Indian MMND family F32 (haplogroup R31b)."),
    ("m.3565A>G", "MT-ND1", "Protein-Coding", "Haplogroup R24 / A2ae marker (R5a1a in patient)",
     "PMID 23419391: Private variant p.Thr87Ala in South Indian MMND family F27 (haplogroup R5a1a)."),
    ("m.4232T>C", "MT-ND1", "Protein-Coding", "Haplogroup U5a / R / J marker (U2c1 in patient)",
     "PMID 23419391: Private variant p.Ile309Thr in South Indian MMND family F4 (haplogroup U2c1)."),
    ("m.4501C>T", "MT-ND2", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Ser11Pro in South Indian MMND family F35."),
    ("m.4674A>G", "MT-ND2", "Protein-Coding", "Haplogroup H1av1a marker (H2b in patient)",
     "PMID 23419391: Private variant p.Ile69Val in South Indian MMND family F25 (haplogroup H2b)."),
    ("m.5046G>A", "MT-ND2", "Protein-Coding", "Recurrent M / N / L marker",
     "PMID 23419391: Private variant p.Val193Ile in South Indian MMND family F31 (haplogroup M4''67)."),
    ("m.5319A>G", "MT-ND2", "Protein-Coding", "Haplogroup M1a1b1 / M5c / U5a1a2 marker",
     "PMID 23419391: Private variant p.Thr284Ala in South Indian MMND family F17 (haplogroup M6a)."),
    ("m.5461C>T", "MT-ND2", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Ala331Val in South Indian MMND family F32."),
    ("m.6250C>T", "MT-CO1", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Ala116Val in South Indian MMND family F31."),
    ("m.7149A>G", "MT-CO1", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Ile416Val in South Indian MMND family F20 (haplogroup M38a)."),
    ("m.7229A>G", "MT-CO1", "Protein-Coding", "Haplogroup X2a1b1 / J1b1a1d marker (M52a in patient)",
     "PMID 23419391: Private variant p.Met466Gly in South Indian MMND family F35 (haplogroup M52a)."),
    ("m.7664G>A", "MT-CO2", "Protein-Coding", "Haplogroup M62 / B4b1a1a marker (U5a1d2b in patient)",
     "PMID 23419391: Private variant p.Ala27Thr in South Indian MMND family F16 (haplogroup U5a1d2b)."),
    ("m.7830G>A", "MT-CO2", "Protein-Coding", "Haplogroup N1 / N9 marker (G2a1 in patient)",
     "PMID 23419391: Private variant p.Arg82His in South Indian MMND family F13 (haplogroup G2a1)."),
    ("m.7854T>C", "MT-CO2", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Val90Ala in sporadic South Indian MMND family F18 (haplogroup U2a)."),
    ("m.8133C>T", "MT-CO2", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Thr183Ile in sporadic South Indian MMND family F18."),
    ("m.8302A>G", "MT-TK", "tRNA", "Rare / Non-Haplogroup Marker (R background)",
     "PMID 23419391: Observed in 3/40 unrelated South Indian familial MMNDV families (F3 [R8b1], F28 [R*], F36 [R*]) with >82% mutant load; absent in 300 matched controls."),
    ("m.8436C>T", "MT-ATP8", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Thr24Ile in South Indian MMND family F7 (haplogroup M3a2)."),
    ("m.9055G>A", "MT-ATP6", "Protein-Coding", "Haplogroup U8 / U5 / M / H marker",
     "PMID 23419391: Private variant p.Ala177Thr in South Indian MMND family F38 (haplogroup U4b1a1)."),
    ("m.9098T>C", "MT-ATP6", "Protein-Coding", "Haplogroup M57 / L3 / B2c marker",
     "PMID 23419391: Private variant p.Ile191Thr in South Indian MMND family F4."),
    ("m.9140C>T", "MT-ATP6", "Protein-Coding", "Haplogroup O marker",
     "PMID 23419391: Private variant p.Ala205Val in South Indian MMND family F27."),
    ("m.9316T>C", "MT-CO3", "Protein-Coding", "Haplogroup M22a / H3as marker (M2a1 in patient)",
     "PMID 23419391: Private variant p.Pro37Ser in South Indian MMND family F22 (haplogroup M2a1)."),
    ("m.9612G>A", "MT-CO3", "Protein-Coding", "Haplogroup H49a2 / W1b marker",
     "PMID 23419391: Private variant p.Val136Met in South Indian MMND family F35."),
    ("m.9948G>A", "MT-CO3", "Protein-Coding", "Haplogroup U8b1a1 / A10 marker (M66 in patient)",
     "PMID 23419391: Private variant p.Val248Ile in South Indian MMND family F9 (haplogroup M66)."),
    ("m.10084T>C", "MT-ND3", "Protein-Coding", "Haplogroup R5a1a / U5 / U7 marker (R6a in patient)",
     "PMID 23419391: Private variant p.Ile9Thr in South Indian MMND family F15 (haplogroup R6a)."),
    ("m.10610A>G", "MT-ND4L", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Met47Ile observed in 2 unrelated South Indian MMND families (F9 and F11, haplogroup M66)."),
    ("m.11061C>T", "MT-ND4", "Protein-Coding", "Haplogroup R11 / Q2 / L0d3 marker",
     "PMID 23419391: Private variant p.Ser101Pro in South Indian MMND family F17."),
    ("m.11321A>G", "MT-ND4", "Protein-Coding", "Haplogroup R14 marker (M5a2a in patient)",
     "PMID 23419391: Private homoplasmic variant p.Asn188Asp in maternally inherited South Indian MMND pedigree F8 (haplogroup M5a2a)."),
    ("m.12172A>G", "MT-TH", "tRNA", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private mt-tRNA-His variant observed in South Indian MMND family F1 (haplogroup W6)."),
    ("m.12491C>T", "MT-ND5", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Thr52Met in South Indian MMND family F14 (haplogroup R*)."),
    ("m.14061C>T", "MT-ND5", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Ile575Met in South Indian MMND family F7."),
    ("m.14163C>T", "MT-ND6", "Protein-Coding", "Rare / Non-Haplogroup Marker",
     "PMID 23419391: Private variant p.Ala171Thr in sporadic South Indian MMND family F18."),
    ("m.14634T>C", "MT-ND6", "Protein-Coding", "Haplogroup N3 / L3d1b3 marker (U1a3 in patient)",
     "PMID 23419391: Private variant p.Met14Val in South Indian MMND family F24 (haplogroup U1a3)."),
    ("m.14798T>C", "MT-CYB", "Protein-Coding", "Haplogroup J1c / K / T2g marker",
     "PMID 23419391: Private variant p.Phe18Leu in South Indian MMND family F35."),
    ("m.15287T>C", "MT-CYB", "Protein-Coding", "Haplogroup M5a1 / I6a / H10c1 marker (W6 in patient)",
     "PMID 23419391: Private variant p.Pro181Leu in South Indian MMND family F34 (haplogroup W6)."),
    ("m.15323G>A", "MT-CYB", "Protein-Coding", "Haplogroup M3 / G1 / H1m marker",
     "PMID 23419391: Private variant p.Ala193Thr observed in 2 South Indian MMND families (F32 and F40, haplogroup HV).")
]

def get_pos(variant_str):
    m = re.match(r'^m\.(\d+)', variant_str.strip())
    return int(m.group(1)) if m else 99999

def merge_field(existing_val, new_val, sep="; "):
    if not new_val:
        return existing_val
    if not existing_val:
        return new_val
    parts = [p.strip() for p in existing_val.split(sep.strip()) if p.strip()]
    if new_val not in parts:
        parts.append(new_val)
    return sep.join(parts)

sas_af_map = {}
for fname in os.listdir("."):
    if "chrm" in fname.lower() and ".vcf" in fname.lower() and not fname.endswith(".tbi"):
        with gzip.open(fname, mode="rt", encoding="utf-8", errors="ignore") as vf:
            for line in vf:
                if line.startswith("#"):
                    continue
                cols = line.strip().split("\t")
                hgvs = f"m.{cols[1]}{cols[3]}>{cols[4]}"
                info = dict(item.split("=", 1) for item in cols[7].split(";") if "=" in item)
                hom = info.get("pop_AF_hom", "").split("|")
                het = info.get("pop_AF_het", "").split("|")
                sas_af_map[hgvs] = (
                    str(round(float(hom[8]), 6)) if len(hom) > 8 and hom[8] not in ("", ".", "NA") else "0",
                    str(round(float(het[8]), 6)) if len(het) > 8 and het[8] not in ("", ".", "NA") else "0"
                )
        break

with open(INPUT_DB, mode="r", encoding="utf-8-sig") as f:
    reader = csv.DictReader(f)
    headers = reader.fieldnames
    db = {r["Variant_rCRS"].strip(): r for r in reader if r.get("Variant_rCRS")}

added_mmnd = 0
updated_mmnd = 0

for var, locus, reg_type, hap_flag, clin_note in MMND_VARIANTS:
    if var in db:
        row = db[var]
        row["Neuro_Phenotype"] = merge_field(row["Neuro_Phenotype"], "Madras Motor Neuron Disease (MMND)")
        row["PMID_or_DOI"] = merge_field(row["PMID_or_DOI"], "23419391")
        if "Manual Seed" in row["Indian_Cohort_Origin"]:
            row["Indian_Cohort_Origin"] = "South India (NIMHANS/CCMB: Karnataka, Andhra Pradesh, Tamil Nadu, Kerala)"
        else:
            row["Indian_Cohort_Origin"] = merge_field(row["Indian_Cohort_Origin"], "South India (NIMHANS/CCMB)")
        row["Indian_Clinical_Note"] = merge_field(row["Indian_Clinical_Note"], clin_note, sep=" | ")
        if not row["Heteroplasmy_Tissue"] and var == "m.8302A>G":
            row["Heteroplasmy_Tissue"] = "Blood (>82% mutant / 11-18% WT by PCR-RFLP)"
        updated_mmnd += 1
    else:
        af_hom, af_het = sas_af_map.get(var, ("0", "0"))
        af_val = float(af_hom)
        if af_val > 0.01:
            cg_code = "BA1"
        elif af_val > 0.005:
            cg_code = "BS1"
        elif af_val <= 0.00002:
            cg_code = "PM2_Supporting"
        else:
            cg_code = ""

        db[var] = {
            "Variant_rCRS": var,
            "Locus": locus,
            "Region_Type": reg_type,
            "Neuro_Phenotype": "Madras Motor Neuron Disease (MMND)",
            "MITOMAP_Status": "",
            "ClinGen_VCEP_Call": "",
            "gnomAD_SAS_Homoplasmic_AF": af_hom,
            "gnomAD_SAS_Heteroplasmic_AF": af_het,
            "Indian_Haplogroup_Flag": hap_flag,
            "InSilico_Score": "",
            "ClinGen_mtDNA_Codes": cg_code,
            "Indian_Clinical_Note": clin_note,
            "IndiGenomes_AF": "",
            "Heteroplasmy_Tissue": "Blood (Sanger complete mtDNA)",
            "Indian_Cohort_Origin": "South India (NIMHANS/CCMB: Karnataka, Andhra Pradesh, Tamil Nadu, Kerala)",
            "PMID_or_DOI": "23419391"
        }
        added_mmnd += 1

final_list = sorted(db.values(), key=lambda r: get_pos(r["Variant_rCRS"]))

with open(RELEASE_CSV, mode="w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=headers)
    writer.writeheader()
    writer.writerows(final_list)

print("=== IndiNeuroMitoDB v1.0 RELEASE COMPLETE ===")
print(f"MMND variants updated: {updated_mmnd} | New MMND variants added: {added_mmnd}")
print(f"Total Strictly Indian-Verified Variants in {RELEASE_CSV}: {len(final_list)}")


