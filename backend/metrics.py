"""Calculate gene metrics and map to RGB values."""
import numpy as np
import colorsys
from collections import Counter
from itertools import product
from typing import List, Dict, Optional
from parser import Gene


# Standard genetic code codon table
CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

# Group codons by amino acid
AMINO_ACID_CODONS = {}
for codon, aa in CODON_TABLE.items():
    if aa != '*':  # Skip stop codons
        AMINO_ACID_CODONS.setdefault(aa, []).append(codon)

# All 16 dinucleotides
DINUCLEOTIDES = [''.join(d) for d in product('ATGC', repeat=2)]


def gc_content(sequence: str) -> float:
    """Calculate GC content (0-1)."""
    seq = sequence.upper()
    return (seq.count('G') + seq.count('C')) / len(seq) if seq else 0


def codon_counts(sequence: str) -> Counter:
    """Count codons in a coding sequence."""
    seq = sequence.upper().replace('U', 'T')
    counts = Counter()
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        if codon in CODON_TABLE:
            counts[codon] += 1
    return counts


def compute_rscu(codon_freqs: Counter) -> Dict[str, float]:
    """Compute Relative Synonymous Codon Usage (RSCU).

    RSCU = observed / expected, where expected = total_for_aa / num_synonymous_codons
    RSCU > 1 means codon is preferred, RSCU < 1 means avoided.
    """
    rscu = {}
    for aa, codons in AMINO_ACID_CODONS.items():
        total = sum(codon_freqs.get(c, 0) for c in codons)
        n_codons = len(codons)
        expected = total / n_codons if n_codons > 0 else 0
        for codon in codons:
            if expected > 0:
                rscu[codon] = codon_freqs.get(codon, 0) / expected
            else:
                rscu[codon] = 1.0  # Default when no data
    return rscu


def codon_adaptation_index(gene_sequence: str, reference_rscu: Dict[str, float]) -> float:
    """Calculate Codon Adaptation Index (CAI) for a gene.

    CAI measures how well a gene's codon usage matches the reference (genome-wide) usage.
    Returns 0-1 where 1 = perfect match to highly expressed genes' codon preference.
    """
    seq = gene_sequence.upper().replace('U', 'T')
    if len(seq) < 3:
        return 0.5

    # Get max RSCU per amino acid for w calculation
    max_rscu = {}
    for aa, codons in AMINO_ACID_CODONS.items():
        max_rscu[aa] = max(reference_rscu.get(c, 1.0) for c in codons)

    log_sum = 0.0
    codon_count = 0

    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        if codon not in CODON_TABLE or CODON_TABLE[codon] == '*':
            continue
        aa = CODON_TABLE[codon]
        if aa not in max_rscu or max_rscu[aa] == 0:
            continue

        # w = RSCU(codon) / max_RSCU(aa)
        w = reference_rscu.get(codon, 1.0) / max_rscu[aa]
        if w > 0:
            log_sum += np.log(w)
            codon_count += 1

    if codon_count == 0:
        return 0.5

    # CAI = geometric mean of w values
    cai = np.exp(log_sum / codon_count)
    return float(np.clip(cai, 0, 1))


def dinucleotide_frequencies(sequence: str) -> Dict[str, float]:
    """Calculate dinucleotide frequencies."""
    seq = sequence.upper()
    if len(seq) < 2:
        return {d: 0.0625 for d in DINUCLEOTIDES}  # Uniform default

    counts = Counter(seq[i:i+2] for i in range(len(seq) - 1))
    total = sum(counts.get(d, 0) for d in DINUCLEOTIDES)
    if total == 0:
        return {d: 0.0625 for d in DINUCLEOTIDES}

    return {d: counts.get(d, 0) / total for d in DINUCLEOTIDES}


def nucleotide_frequencies(sequence: str) -> Dict[str, float]:
    """Calculate single nucleotide frequencies."""
    seq = sequence.upper()
    if not seq:
        return {'A': 0.25, 'T': 0.25, 'G': 0.25, 'C': 0.25}

    counts = Counter(seq)
    total = sum(counts.get(n, 0) for n in 'ATGC')
    if total == 0:
        return {'A': 0.25, 'T': 0.25, 'G': 0.25, 'C': 0.25}

    return {n: counts.get(n, 0) / total for n in 'ATGC'}


def karlin_signature(sequence: str) -> Dict[str, float]:
    """Calculate Karlin dinucleotide signature (relative abundance).

    ρ*XY = f(XY) / (f(X) * f(Y))
    Values around 1.0 = expected, >1 = overrepresented, <1 = underrepresented.
    """
    mono = nucleotide_frequencies(sequence)
    di = dinucleotide_frequencies(sequence)

    signature = {}
    for dinuc in DINUCLEOTIDES:
        x, y = dinuc[0], dinuc[1]
        expected = mono[x] * mono[y]
        if expected > 0:
            signature[dinuc] = di[dinuc] / expected
        else:
            signature[dinuc] = 1.0

    return signature


def karlin_distance(gene_sig: Dict[str, float], ref_sig: Dict[str, float]) -> float:
    """Calculate distance between gene and reference Karlin signatures.

    Uses delta* = (1/16) * sum(|ρ*XY_gene - ρ*XY_ref|)
    Returns value typically 0-0.2, normalized to 0-1 for visualization.
    """
    delta = sum(abs(gene_sig.get(d, 1.0) - ref_sig.get(d, 1.0)) for d in DINUCLEOTIDES) / 16
    # Normalize: typical delta* range is 0-0.25 for within-genome variation
    # Using 0.25 divisor to spread values better and avoid saturation
    # HGT genes typically have delta* > 0.05
    return float(np.clip(delta / 0.25, 0, 1))


def normalize(value: float, min_val: float, max_val: float, default: int = 127) -> int:
    """Normalize value to 0-255 range."""
    if max_val == min_val:
        return default
    return int(np.clip(255 * (value - min_val) / (max_val - min_val), 0, 255))


def gene_to_rgb_relative(cai: float, gc: float, karlin_dist: float, ranges: dict) -> Dict:
    """RGB using per-genome normalization.

    R = CAI (codon bias) - normalized within genome
    G = GC content - normalized within genome
    B = Karlin distance (gene vs genome) - normalized within genome
    """
    return {
        "r": normalize(cai, ranges['cai'][0], ranges['cai'][1]),
        "g": normalize(gc, ranges['gc'][0], ranges['gc'][1]),
        "b": normalize(karlin_dist, ranges['karlin'][0], ranges['karlin'][1])
    }


def gene_to_rgb_absolute(cai: float, gc: float, karlin_dist: float) -> Dict:
    """RGB using fixed biological scales for cross-genome comparison.

    R = CAI (0.5-0.9 typical range for better spread in bacterial genes)
    G = GC content (10%-90% range)
    B = Karlin distance (0 = matches genome, 1 = very different, potential HGT)
    """
    return {
        "r": int(np.clip(255 * (cai - 0.5) / 0.4, 0, 255)),      # CAI 0.5-0.9
        "g": int(np.clip(255 * (gc - 0.10) / 0.80, 0, 255)),     # 10%-90% GC
        "b": int(np.clip(255 * karlin_dist, 0, 255))             # 0-1 (normalized delta*)
    }


def gene_to_hsl(cai: float, gc: float, karlin_dist: float, ranges: dict) -> Dict:
    """HSL color space for perceptual differentiation.

    Hue = GC content (taxonomic identity)
    Saturation = Karlin typicality (low distance = saturated = typical gene)
    Lightness = CAI (high expression = bright)
    """
    h = np.clip(0.1 + 0.7 * ((gc - 0.25) / 0.50), 0, 0.85)
    # Invert karlin: low distance = high saturation (typical genes are saturated)
    s = 0.3 + 0.7 * (1.0 - normalize(karlin_dist, ranges['karlin'][0], ranges['karlin'][1], 127) / 255)
    l = 0.25 + 0.5 * (normalize(cai, ranges['cai'][0], ranges['cai'][1], 127) / 255)

    r, g, b = colorsys.hls_to_rgb(h, l, s)
    return {"r": int(r * 255), "g": int(g * 255), "b": int(b * 255)}


def histogram_equalize(values: List[float]) -> List[float]:
    """Spread values evenly across 0-1 range."""
    if len(values) <= 1:
        return [0.5] * len(values)
    sorted_idx = np.argsort(values)
    ranks = np.empty_like(sorted_idx)
    ranks[sorted_idx] = np.arange(len(values))
    return (ranks / (len(values) - 1)).tolist()


def process_genes(genes: List[Gene], color_mode: str = "absolute") -> List[Dict]:
    """Process genes and compute colors based on mode.

    Color channels:
    - R: CAI (Codon Adaptation Index) - measures codon bias relative to genome
    - G: GC content - taxonomic signature
    - B: Karlin distance - gene vs genome dinucleotide signature (HGT detection)
    """
    if not genes:
        return []

    # Compute genome-wide references
    all_sequences = ''.join(g.sequence for g in genes)

    # Genome-wide codon frequencies for RSCU reference
    genome_codon_counts = Counter()
    for g in genes:
        genome_codon_counts.update(codon_counts(g.sequence))
    genome_rscu = compute_rscu(genome_codon_counts)

    # Genome-wide Karlin signature as reference
    genome_karlin = karlin_signature(all_sequences)

    # Compute per-gene metrics
    gcs = [gc_content(g.sequence) for g in genes]
    cais = [codon_adaptation_index(g.sequence, genome_rscu) for g in genes]

    # Karlin distance: each gene vs genome average
    gene_karlins = [karlin_signature(g.sequence) for g in genes]
    karlin_dists = [karlin_distance(gk, genome_karlin) for gk in gene_karlins]
    lengths = [g.length for g in genes]

    ranges = {
        'cai': (min(cais), max(cais)),
        'gc': (min(gcs), max(gcs)),
        'karlin': (min(karlin_dists), max(karlin_dists))
    }

    # Pre-compute equalized values for enhanced mode
    eq_data = None
    if color_mode == "enhanced":
        eq_data = {
            'cai': histogram_equalize(cais),
            'gc': histogram_equalize(gcs),
            'karlin': histogram_equalize(karlin_dists)
        }

    results = []
    for i, gene in enumerate(genes):
        if color_mode == "absolute":
            color = gene_to_rgb_absolute(cais[i], gcs[i], karlin_dists[i])
        elif color_mode == "hsl":
            color = gene_to_hsl(cais[i], gcs[i], karlin_dists[i], ranges)
        elif color_mode == "enhanced":
            color = {
                "r": int(255 * eq_data['cai'][i]),
                "g": int(255 * eq_data['gc'][i]),
                "b": int(255 * eq_data['karlin'][i])
            }
        else:
            color = gene_to_rgb_relative(cais[i], gcs[i], karlin_dists[i], ranges)

        results.append({
            "name": gene.name,
            "start": gene.start,
            "end": gene.end,
            "strand": gene.strand,
            "length": gene.length,
            "gc": round(gcs[i], 4),
            "cai": round(cais[i], 4),
            "karlin": round(karlin_dists[i], 4),
            "color": color
        })

    return results
