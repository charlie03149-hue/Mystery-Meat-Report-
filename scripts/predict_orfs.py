"""Translate the five R-selected representatives using the Week 7 example.

The course worksheet demonstrates SeqIO.parse, Seq.translate, splitting a
translation at stop codons, and writing SeqRecord objects with SeqIO.write.
To stay within those demonstrated interfaces, this script checks the three
forward reading frames, as in the worked example. It records the longest
stop-free segment as a candidate ORF; it does not claim to search the reverse
strand or independently verify start codons.
"""

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


representative_ids = [
    "seq003|outlet_08",
    "seq013|outlet_01",
    "seq069|outlet_01",
    "seq060|outlet_08",
    "seq011|outlet_06",
]

representative_records = []
for record in SeqIO.parse("results/all_sequences.fasta", "fasta"):
    if record.id in representative_ids:
        representative_records.append(record)

protein_records = []
orf_rows = []

for record in representative_records:
    dna_seq = record.seq
    best_orf = ""
    best_frame = None

    # Translate the three forward reading frames, following the class example.
    for frame in range(3):
        protein = dna_seq[frame:].translate(to_stop=False)
        fragments = str(protein).split("*")
        longest_in_frame = max(fragments, key=len)

        if len(longest_in_frame) > len(best_orf):
            best_orf = longest_in_frame
            best_frame = frame

    protein_record = SeqRecord(
        Seq(best_orf),
        id=record.id,
        name=record.id,
        description="Longest stop-free forward-frame candidate",
    )
    protein_records.append(protein_record)
    orf_rows.append((record.id, best_frame, len(best_orf)))

SeqIO.write(protein_records, "results/representative_proteins.faa", "fasta")

print("sequence_id\tframe\tprotein_length_aa")
for sequence_id, frame, protein_length in orf_rows:
    print(f"{sequence_id}\t{frame}\t{protein_length}")
