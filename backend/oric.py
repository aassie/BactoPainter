"""OriC detection via GC skew analysis."""
from typing import List
from parser import Gene

# Default window size for GC skew calculation (in base pairs)
WINDOW_SIZE = 1000


def cumulative_gc_skew(sequence: str, window: int = WINDOW_SIZE) -> List[float]:
    """Calculate cumulative GC skew across sequence."""
    skew = 0.0
    skews = []
    
    for i in range(0, len(sequence), window):
        chunk = sequence[i:i + window].upper()
        # Skip incomplete final window (less than half window size)
        if len(chunk) < window // 2:
            continue
        g = chunk.count('G')
        c = chunk.count('C')
        if g + c > 0:
            skew += (g - c) / (g + c)
        skews.append(skew)
    
    return skews


def find_oric_position(sequence: str, window: int = WINDOW_SIZE) -> int:
    """Find OriC as minimum of cumulative GC skew."""
    skews = cumulative_gc_skew(sequence, window)
    min_idx = skews.index(min(skews))
    return min_idx * window  # Convert back to base position


def reorder_genes_from_oric(genes: List[Gene], oric_pos: int, genome_length: int) -> List[Gene]:
    """Reorder genes starting from OriC position (circular genome)."""
    def circular_distance(gene: Gene) -> int:
        dist = gene.start - oric_pos
        if dist < 0:
            dist += genome_length
        return dist
    
    return sorted(genes, key=circular_distance)
