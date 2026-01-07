#!/usr/bin/env python3
"""BactoPainter: Generate color representation of bacterial genome."""
import argparse
from pathlib import Path

from parser import parse_genbank, parse_fasta_with_gff
from oric import find_oric_position, reorder_genes_from_oric
from metrics import process_genes


def main():
    parser = argparse.ArgumentParser(
        description="Generate gene color data from bacterial genome"
    )
    parser.add_argument("input", type=Path, help="GenBank (.gb/.gbk) or FASTA file")
    parser.add_argument("--gff", type=Path, help="GFF3 file (required if input is FASTA)")
    parser.add_argument("-o", "--output", type=Path, default=Path("genes.tsv"),
                        help="Output TSV file (default: genes.tsv)")
    parser.add_argument("--no-oric", action="store_true",
                        help="Skip OriC detection, keep original gene order")
    parser.add_argument("--color-mode", choices=["relative", "absolute", "enhanced", "hsl"],
                        default="absolute",
                        help="Color mapping mode: absolute (fixed biological scales, default), "
                             "relative (normalize within genome), enhanced (histogram equalized), "
                             "hsl (perceptual color space)")

    args = parser.parse_args()
    
    # Parse genome
    print(f"Parsing {args.input}...")
    annotated_oric = None
    genome_name = None
    if args.input.suffix in ('.gb', '.gbk', '.gbff', '.genbank'):
        sequence, genes, annotated_oric, genome_name = parse_genbank(args.input)
        if genome_name:
            print(f"Organism: {genome_name}")
    elif args.input.suffix in ('.fa', '.fasta', '.fna'):
        if not args.gff:
            raise ValueError("GFF file required for FASTA input")
        sequence, genes = parse_fasta_with_gff(args.input, args.gff)
    else:
        raise ValueError(f"Unknown file format: {args.input.suffix}")

    print(f"Found {len(genes)} genes")

    # Find OriC and reorder
    oric_pos = None
    if not args.no_oric:
        if annotated_oric is not None:
            oric_pos = annotated_oric
            print(f"Using annotated OriC at position {oric_pos:,}")
        else:
            print("No OriC annotation found, detecting via GC skew...")
            oric_pos = find_oric_position(sequence)
            print(f"OriC detected at position {oric_pos:,}")
        genes = reorder_genes_from_oric(genes, oric_pos, len(sequence))
    
    # Calculate metrics and colors
    print(f"Calculating gene metrics (color mode: {args.color_mode})...")
    gene_data = process_genes(genes, args.color_mode)

    # Write TSV
    with open(args.output, 'w') as f:
        # Header with metadata as comments
        f.write(f"#genome_name={genome_name if genome_name else ''}\n")
        f.write(f"#genome_length={len(sequence)}\n")
        f.write(f"#gene_count={len(genes)}\n")
        f.write(f"#oric_position={oric_pos if oric_pos is not None else ''}\n")
        f.write(f"#color_mode={args.color_mode}\n")
        # Column headers
        f.write("name\tstart\tend\tstrand\tlength\tgc\tcai\tkarlin\tr\tg\tb\n")
        # Data rows
        for gene in gene_data:
            f.write(f"{gene['name']}\t{gene['start']}\t{gene['end']}\t{gene['strand']}\t{gene['length']}\t"
                    f"{gene['gc']}\t{gene['cai']}\t{gene['karlin']}\t"
                    f"{gene['color']['r']}\t{gene['color']['g']}\t{gene['color']['b']}\n")

    print(f"Output written to {args.output}")


if __name__ == "__main__":
    main()
