"""Combine five representative proteins, references and one outgroup for MAFFT."""

from pathlib import Path
from Bio import SeqIO

root = Path(__file__).resolve().parents[1]
representative_file = root / "results/representative_proteins.faa"
reference_file = root / "results/reference_proteins.faa"
output_file = root / "results/phylogeny_sequences.faa"
representative_groups = {
    "seq003|outlet_08": 1, "seq013|outlet_01": 2,
    "seq069|outlet_01": 3, "seq060|outlet_08": 4,
    "seq011|outlet_06": 5,
}
records = []
for record in SeqIO.parse(representative_file, "fasta"):
    group = representative_groups[record.id]
    record.id = f"query_group{group}_{record.id.replace('|', '_')}"
    record.name = record.id
    record.description = record.id
    record.seq = record.seq.rstrip("*")
    records.append(record)
for record in SeqIO.parse(reference_file, "fasta"):
    parts = record.description.split(" | ")
    organism = parts[0].replace(record.id, "").strip() if parts else record.id
    short_name = "_".join(organism.split()[:2]).replace("(", "").replace(")", "")
    record.id = f"{record.id}_{short_name}"
    record.name = record.id
    record.description = record.id
    records.append(record)
SeqIO.write(records, output_file, "fasta")
print(f"Wrote {len(records)} protein sequences to {output_file}")
