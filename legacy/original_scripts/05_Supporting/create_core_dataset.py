import csv
import re
from pathlib import Path
from collections import Counter

base = Path.cwd()
og_dir = base / "Single_Copy_Ortholog_Sequences"
annotation_file = base / "Single_Copy_Core_Proteins.tsv"
source_dir = base.parents[1]

def read_fasta(path):
    records = []
    header = None
    seq = []

    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header = line[1:]
                seq = []
            else:
                seq.append(line)

    if header is not None:
        records.append((header, "".join(seq)))

    return records

def accession(header):
    return header.split()[0].split(".")[0] + (
        "." + header.split()[0].split(".")[1]
        if "." in header.split()[0] else ""
    )

def clean_name(name):
    name = re.sub(r"^MAG:\s*", "", name, flags=re.I)
    name = re.sub(r"\s*\[.*?\]", "", name)
    name = re.sub(r",?\s*partial$", "", name, flags=re.I)
    return name.strip()

# Read all original strain FASTA files
source_records = {}

source_files = sorted(
    source_dir.glob("[0-9]*protein.faa"),
    key=lambda p: int(re.match(r"\d+", p.name).group())
)

if len(source_files) != 20:
    raise SystemExit(f"ERROR: Expected 20 source files, found {len(source_files)}")

for path in source_files:
    for header, sequence in read_fasta(path):
        acc = accession(header)
        source_records[acc] = {
            "file": path.name,
            "header": header,
            "description": " ".join(header.split()[1:]),
        }

# Read orthogroup annotation table
with open(annotation_file, newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

if len(rows) != 87:
    raise SystemExit(f"ERROR: Expected 87 orthogroups, found {len(rows)}")

details = []
master = []
combined_fasta = []
errors = []

for row in rows:
    og = row["Orthogroup"]
    accessions = [x.strip() for x in row["Protein_Accessions"].split(";")]
    names = [x.strip() for x in row["Protein_Names"].split(";")]

    fasta_path = og_dir / f"{og}.fa"

    if not fasta_path.exists():
        errors.append(f"{og}: FASTA file missing")
        continue

    fasta_records = read_fasta(fasta_path)

    if len(accessions) != 20 or len(names) != 20:
        errors.append(
            f"{og}: accession count={len(accessions)}, annotation count={len(names)}"
        )
        continue

    if len(fasta_records) != 20:
        errors.append(f"{og}: FASTA sequence count={len(fasta_records)}")
        continue

    fasta_accessions = [accession(h) for h, s in fasta_records]

    if set(accessions) != set(fasta_accessions):
        errors.append(f"{og}: FASTA and annotation accessions do not match")
        continue

    cleaned_names = [clean_name(n) for n in names]
    representative = Counter(cleaned_names).most_common(1)[0][0]

    notes = []
    if any("partial" in n.lower() for n in names):
        notes.append("Partial annotation present")
    if any("MAG:" in n for n in names):
        notes.append("MAG-derived annotation present")
    if any("hypothetical" in n.lower() for n in names):
        notes.append("Hypothetical annotation present")
    if len(set(x.lower() for x in cleaned_names)) > 1:
        notes.append("Annotation variation; functional review needed")

    master.append({
        "Orthogroup_ID": og,
        "Strains_Present": row["Strains_Present"],
        "Protein_Accessions": "; ".join(accessions),
        "Representative_Protein_Name": representative,
        "Original_Protein_Annotations": "; ".join(names),
        "Annotation_Notes": "; ".join(notes) if notes else "No flagged annotation",
    })

    for header, sequence in fasta_records:
        acc = accession(header)
        source = source_records.get(acc)

        if source is None:
            errors.append(f"{og}: accession {acc} absent from original FASTA files")
            continue

        strain_match = re.search(r"str\.\s*([^\]]+)", source["header"])
        strain = strain_match.group(1) if strain_match else source["file"]

        original_index = accessions.index(acc)
        protein_name = names[original_index]

        details.append({
            "Orthogroup_ID": og,
            "Strain_or_Source": strain,
            "Source_FASTA": source["file"],
            "Accession": acc,
            "Protein_Name": protein_name,
            "Sequence_Length_aa": len(sequence),
            "Annotation_Notes": "; ".join(
                flag for flag, condition in [
                    ("Partial", "partial" in protein_name.lower()),
                    ("MAG-derived", "MAG:" in protein_name),
                    ("Hypothetical", "hypothetical" in protein_name.lower()),
                ] if condition
            ) or "No flagged annotation",
            "Protein_Sequence": sequence,
        })

        combined_fasta.append(f">{og}|{strain}|{acc}\n{sequence}\n")

if errors:
    print("VALIDATION FAILED. No output files created.")
    for error in errors:
        print(error)
    raise SystemExit(1)

if len(master) != 87 or len(details) != 1740:
    raise SystemExit(
        f"ERROR: Expected 87 orthogroups and 1740 proteins; "
        f"found {len(master)} and {len(details)}"
    )

def write_tsv(path, records):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(records[0].keys()),
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(records)

write_tsv(base / "Single_Copy_Core_Orthogroup_Master.tsv", master)
write_tsv(base / "Single_Copy_Core_Protein_Details.tsv", details)

with open(base / "Single_Copy_Core_Proteins_87_OGs.faa", "w") as handle:
    handle.writelines(combined_fasta)

print("SUCCESS: Dataset created and validated.")
print("Orthogroups:", len(master))
print("Protein sequences:", len(details))
print("Source FASTA files:", len(source_files))
print("Master annotation table: Single_Copy_Core_Orthogroup_Master.tsv")
print("Detailed protein table: Single_Copy_Core_Protein_Details.tsv")
print("Combined FASTA: Single_Copy_Core_Proteins_87_OGs.faa")
