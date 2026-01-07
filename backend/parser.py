"""Parse GenBank/FASTA files and extract gene features."""
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation
from dataclasses import dataclass
from typing import List
from pathlib import Path


@dataclass
class Gene:
    name: str
    start: int
    end: int
    strand: int
    sequence: str
    is_circular: bool = False  # True if gene spans circular origin

    @property
    def length(self) -> int:
        # For circular genes, use actual sequence length
        if self.is_circular:
            return len(self.sequence)
        return self.end - self.start


def parse_genbank(filepath: Path) -> tuple[str, List[Gene], int | None, str | None]:
    """Parse GenBank file, return full sequence, gene list, annotated OriC position, and organism name.

    If multiple records exist (e.g., chromosome + plasmids), uses the longest one.
    Returns (sequence, genes, oric_position, organism_name).
    """
    records = list(SeqIO.parse(filepath, "genbank"))

    if not records:
        raise ValueError(f"No records found in {filepath}")

    # Use the longest record (typically the main chromosome)
    record = max(records, key=lambda r: len(r.seq))

    if len(records) > 1:
        print(f"  Found {len(records)} records, using largest: {record.id} ({len(record.seq):,} bp)")

    full_sequence = str(record.seq)
    genes = []
    oric_position = None

    # Extract organism name from annotations
    organism_name = record.annotations.get("organism", None)

    for feature in record.features:
        if feature.type == "CDS":
            name = feature.qualifiers.get("gene",
                   feature.qualifiers.get("locus_tag", ["unknown"]))[0]

            # Extract sequence (works correctly for compound locations)
            seq = str(feature.location.extract(record.seq))

            # Check if this is a compound location (gene spans circular origin)
            is_circular = isinstance(feature.location, CompoundLocation)

            if is_circular:
                # For genes spanning the origin, use first part's start
                # and store actual length via sequence
                parts = list(feature.location.parts)
                # Find the part that's near the end of the genome (highest start)
                # That's the actual start of transcription
                start_part = max(parts, key=lambda p: int(p.start))
                start = int(start_part.start)
                # End is where transcription ends (in the part near position 0)
                end_part = min(parts, key=lambda p: int(p.start))
                end = int(end_part.end)
            else:
                start = int(feature.location.start)
                end = int(feature.location.end)

            genes.append(Gene(
                name=name,
                start=start,
                end=end,
                strand=feature.location.strand,
                sequence=seq,
                is_circular=is_circular
            ))
        # Look for OriC annotation
        elif feature.type == "rep_origin":
            note = feature.qualifiers.get("note", [""])[0].lower()
            # Check if this is oriC (not other rep_origins)
            if "oric" in note or not note:
                oric_position = int(feature.location.start)

    return full_sequence, genes, oric_position, organism_name


def parse_fasta_with_gff(fasta_path: Path, gff_path: Path) -> tuple[str, List[Gene]]:
    """Parse FASTA + GFF3 annotation."""
    record = SeqIO.read(fasta_path, "fasta")
    full_sequence = str(record.seq)
    genes = []

    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            
            start, end = int(parts[3]) - 1, int(parts[4])  # GFF is 1-based
            strand = 1 if parts[6] == "+" else -1
            
            # Extract gene name from attributes (split on first = only to handle values with =)
            attrs = {}
            for attr in parts[8].split(";"):
                if "=" in attr:
                    key, value = attr.split("=", 1)
                    attrs[key] = value
            name = attrs.get("gene", attrs.get("ID", "unknown"))
            
            seq = full_sequence[start:end]
            if strand == -1:
                seq = str(Seq(seq).reverse_complement())
            
            genes.append(Gene(
                name=name, start=start, end=end,
                strand=strand, sequence=seq
            ))

    return full_sequence, genes
