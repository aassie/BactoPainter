# BactoPainter

Generative art from bacterial genomes. Each gene becomes a colored element based on its biological properties.

## Color Mapping

### RGB Mode (default: `absolute`)

| Channel | Metric | Description |
|---------|--------|-------------|
| **R** | CAI (Codon Adaptation Index) | Codon bias relative to genome average (0.5-0.9 mapped range) |
| **G** | GC content | 10-90% range, strong taxonomic signal |
| **B** | Karlin distance | Gene vs genome dinucleotide signature (δ*/0.25, HGT detection) |

### Color Modes

| Mode | Description |
|------|-------------|
| `absolute` | Fixed biological scales for cross-genome comparison (default) |
| `relative` | Normalize values within each genome |
| `enhanced` | Histogram equalization for maximum contrast |
| `hsl` | Perceptual color space: Hue=GC, Saturation=Karlin typicality, Lightness=CAI |

### Biological Interpretation

- **Red intensity (CAI)**: Bright red = optimized codon usage (likely highly expressed). Dim = rare codons.
- **Green intensity (GC)**: Varies with taxonomic group. Low GC taxa (e.g., *Clostridium*) are dimmer green than high GC taxa (e.g., *Streptomyces*).
- **Blue intensity (Karlin)**: Blue = atypical dinucleotide signature, potential horizontal gene transfer (HGT). Black/dim blue = typical genomic signature.

## Usage

### 1. Process a genome (Python backend)

```bash
cd backend
pip install biopython numpy

# From GenBank file
python main.py genome.gbk -o ../frontend/genes.tsv

# From FASTA + GFF
python main.py genome.fna --gff annotation.gff -o ../frontend/genes.tsv

# Skip OriC detection (keep original gene order)
python main.py genome.gbk --no-oric -o ../frontend/genes.tsv

# Use relative color scaling (normalize within genome)
python main.py genome.gbk --color-mode relative -o ../frontend/genes.tsv
```

### 2. Visualize (p5.js frontend)

```bash
cd frontend
python -m http.server 8000
# Open http://localhost:8000
```

Or open `index.html` directly and upload your `.tsv` file(s).

## Layouts

- **Grid** — Square arrangement, OriC at top-left
- **Linear** — Barcode style, left-to-right from OriC
- **Spiral** — Genes spiral outward from OriC center
- **Circular** — Chromosome view with genome name in center, OriC at 12 o'clock

## Controls

### Layout
- **Layout** — Grid, Linear Barcode, Spiral, or Circular Chromosome
- **Multi** — Side by side or stacked when viewing multiple genomes
- **Genomes/Row** — Number of genomes per row in grid layout (auto if empty)
- **Order** — Sort genomes by name, size, or gene count

### Size
- **Cell Size** — Adjust gene element size (1-50)
- **Height** — Manual height multiplier (1x-10x)
- **Cells/Row** — Manual grid width (auto if empty)
- **Line Gap** — Spacing between genomes in stacked linear view
- **Weight by gene size** — Scale elements by gene length (0.5x-1.5x)
- **Extend ring inward** — Circular mode: vary ring depth by gene size

### Color
- **Hue Shift** — Rotate colors around the color wheel (0-360°)

### Export
- **Save PNG** — Export current visualization
- **Save HQ PNG** — Export high-quality PNG with legend (2x-8x scale)
- **Clear All** — Remove all loaded genomes

## TSV Output Format

The backend generates TSV files with metadata headers:

```
#genome_name=Escherichia coli str. K-12 substr. MG1655
#genome_length=4641652
#gene_count=4285
#oric_position=3923882
#color_mode=absolute
name	start	end	strand	length	gc	cai	karlin	r	g	b
dnaA	0	1356	1	1356	0.5184	0.7821	0.0234	182	134	6
...
```

- **cai**: Codon Adaptation Index (0-1, higher = more optimized codon usage)
- **karlin**: Karlin distance from genome average (0-1, higher = more atypical signature)

## OriC Detection

Genes are automatically reordered starting from the origin of replication (OriC):

1. If the GenBank file contains a `rep_origin` annotation with "oriC" in the note, it uses that position
2. Otherwise, OriC is detected as the minimum of cumulative GC skew

Use `--no-oric` to skip reordering and keep original gene order.

## Example Genomes

Download GenBank files from NCBI:

- *E. coli* K-12: [NC_000913.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3)
- *B. subtilis* 168: [NC_000964.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000964.3)
- *H. pylori* 26695: [NC_000915.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_000915.1)
- *M. tuberculosis* H37Rv: [NC_000962.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000962.3)

## Dependencies

- Python 3.10+
- BioPython
- NumPy
- p5.js (loaded via CDN)
