# Comparative Bioinformatics Analysis of 16S rRNA Gene Sequences in Selected Bacterial Species Using BLAST and Python

An end-to-end, reproducible computational biotechnology and bioinformatics project that retrieves **real NCBI RefSeq 16S rRNA DNA sequences** for five bacterial species, performs pairwise **BLAST-style local and global alignments**, runs **Multiple Sequence Alignment (MSA)**, calculates **nucleotide composition and GC content**, models **Jukes-Cantor (`JC69`) evolutionary distances**, reconstructs **Neighbor-Joining & UPGMA phylogenetic trees**, and delivers publication-quality figures, an interactive **Google Colab notebook**, and a complete research report.

---

## Selected Bacterial Species (Real NCBI RefSeq Records)

| Species | Strain | Gram Stain | Phylum / Family | NCBI RefSeq Accession | Length | GC Content |
| :--- | :--- | :--- | :--- | :--- | :---: | :---: |
| *Escherichia coli* | K-12 substr. MG1655 | Gram-negative | Pseudomonadota / Enterobacteriaceae | [`NR_102804.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_102804.1) | 1,542 bp | 54.35% |
| *Salmonella enterica* | ATCC 13311 | Gram-negative | Pseudomonadota / Enterobacteriaceae | [`NR_119108.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_119108.1) | 1,539 bp | 54.34% |
| *Pseudomonas aeruginosa* | DSM 50071 | Gram-negative | Pseudomonadota / Pseudomonadaceae | [`NR_117678.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_117678.1) | 1,527 bp | 54.29% |
| *Bacillus subtilis* | IAM 12118 | Gram-positive | Bacillota / Bacillaceae | [`NR_112116.2`](https://www.ncbi.nlm.nih.gov/nuccore/NR_112116.2) | 1,550 bp | 55.10% |
| *Staphylococcus aureus* | ATCC 12600 | Gram-positive | Bacillota / Staphylococcaceae | [`NR_118997.2`](https://www.ncbi.nlm.nih.gov/nuccore/NR_118997.2) | 1,552 bp | 51.03% |

---

## Key Biological & Analytical Findings

- **Conserved vs. Hypervariable Architecture:** Across the `1,569 bp` aligned 16S rRNA dataset, **`1,083` columns (`69.02%`) are strictly conserved** across all five species (mean conservation `88.26%`), while Shannon entropy spikes within canonical bacterial hypervariable regions (**V2–V9**, peaking at `0.7012 bits` in **V3**).
- **Closest Evolutionary Pair:** *E. coli* and *S. enterica* (both Enterobacteriaceae) share **`97.07%` MSA sequence identity** (`96.89%` local BLAST-style identity; `JC69 = 0.02986`).
- **Gram-Positive Bacillota Clustering:** *B. subtilis* and *S. aureus* share **`92.02%` MSA identity** (`JC69 = 0.08439`) and cluster together despite *S. aureus* having lower 16S GC content (`51.03%` vs. `55.10%`).
- **Local vs. Global Alignment Sensitivity:** Local BLAST-style alignment consistently reports `+0.20%` to `+1.49%` higher identity than full-length global alignment, demonstrating why unbiased comparative phylogenetics should compute distances over comparable aligned regions.
- **Full Research Report:** Read [REPORT.md](REPORT.md) for full methodology, all quantitative tables, embedded visualizations, biological interpretation, and limitations.

---

## Project Structure

```text
bacterial-16s-rrna-comparative-analysis/
├── data/
│   ├── raw/
│   │   ├── fasta/                             # Individual NCBI RefSeq FASTA files (5 species)
│   │   └── genbank/                           # Full GenBank records with taxonomy & strain metadata
│   └── processed/
│       ├── all_16s_rrna.fasta                 # Combined multi-FASTA dataset
│       └── species_metadata.csv               # Verified accession & taxonomic metadata
├── src/
│   ├── __init__.py
│   ├── config.py                              # Paths, species targets, NCBI accessions
│   ├── ncbi_fetch.py                          # Reproducible NCBI Entrez FASTA/GenBank downloader
│   ├── sequence_metrics.py                    # Base counts, AT/GC content, purine/pyrimidine ratios
│   ├── blast_analysis.py                      # Pairwise local (BLASTn-style) & global alignment
│   ├── msa_analysis.py                        # UPGMA-guided progressive MSA & V1-V9 conservation
│   ├── phylogeny.py                           # p-distance, Jukes-Cantor (JC69), NJ & UPGMA trees
│   ├── visualizations.py                      # 5 publication-quality Matplotlib/Seaborn figures
│   └── notebook_builder.py                    # Generator for the Google Colab / Jupyter notebook
├── notebooks/
│   └── bacterial_16s_rrna_analysis.ipynb      # Interactive Google Colab / Jupyter workflow
├── results/
│   ├── alignment/                             # Aligned FASTA & Clustal-format MSA files
│   ├── blast/                                 # Pairwise alignment tables & formatted BLAST excerpts
│   ├── figures/                               # 5 high-resolution (300 DPI) PNG charts
│   ├── phylogeny/                             # Newick (.nwk) Neighbor-Joining & UPGMA trees
│   └── tables/                                # CSV & JSON summary tables and distance matrices
├── tests/
│   └── test_bioinformatics_pipeline.py        # Automated unit & output verification tests
├── REPORT.md                                  # Complete academic bioinformatics research report
├── requirements.txt                           # Python package dependencies
└── run_pipeline.py                            # Single-command reproducible pipeline runner
```

---

## Quick Start

### Option 1: Run Locally with Python

1. **Create and activate a virtual environment:**

   ```powershell
   python -m venv .venv
   .\.venv\Scripts\Activate.ps1
   pip install -r requirements.txt
   ```

2. **Run the complete pipeline (uses cached NCBI FASTA and MSA files offline in seconds):**

   ```powershell
   python run_pipeline.py
   ```

3. **Optional flags for fresh live queries:**

   ```powershell
   # Re-download FASTA & GenBank records directly from NCBI Entrez
   python run_pipeline.py --download

   # Recompute the Multiple Sequence Alignment from scratch
   python run_pipeline.py --run-msa

   # Submit sequences to live NCBI BLASTn (16S_ribosomal_RNA database)
   python run_pipeline.py --ncbi-blast
   ```

4. **Run automated tests:**

   ```powershell
   pytest -v
   ```

### Option 2: Run in Google Colab

1. Upload [notebooks/bacterial_16s_rrna_analysis.ipynb](notebooks/bacterial_16s_rrna_analysis.ipynb) to **Google Colab** (`colab.research.google.com`).
2. Uncomment the `!pip install -q biopython ...` line in the first code cell and run all cells sequentially.

---

## Generated Outputs

| Component | Artifact |
| :--- | :--- |
| **FASTA Sequences** | [data/raw/fasta/](data/raw/fasta/) and [data/processed/all_16s_rrna.fasta](data/processed/all_16s_rrna.fasta) |
| **GC & Composition Chart** | [fig1_nucleotide_composition_and_gc.png](results/figures/fig1_nucleotide_composition_and_gc.png) |
| **Similarity & JC69 Heatmaps** | [fig2_sequence_similarity_heatmaps.png](results/figures/fig2_sequence_similarity_heatmaps.png) |
| **NJ & UPGMA Phylogenetic Trees** | [fig3_phylogenetic_trees.png](results/figures/fig3_phylogenetic_trees.png) |
| **16S V1–V9 Conservation Profile** | [fig4_conserved_vs_variable_regions.png](results/figures/fig4_conserved_vs_variable_regions.png) |
| **Local vs. Global Identity Chart** | [fig5_local_vs_global_identity.png](results/figures/fig5_local_vs_global_identity.png) |
| **Full Research Report** | [REPORT.md](REPORT.md) |

---

## Suggested 5-Week Study Plan & Resume Bullets

### 5-Week B.Sc. Execution Schedule

- **Week 1:** Understand 16S rRNA structure and retrieve verified RefSeq FASTA/GenBank records (`src/ncbi_fetch.py`).
- **Week 2:** Compare local BLASTn alignments vs. global alignments and compute a multiple sequence alignment (`src/blast_analysis.py`, `src/msa_analysis.py`).
- **Week 3:** Analyze base composition, GC%, and pairwise similarity matrices (`src/sequence_metrics.py`).
- **Week 4:** Compute Jukes-Cantor distances, reconstruct NJ/UPGMA trees, and generate figures (`src/phylogeny.py`, `src/visualizations.py`).
- **Week 5:** Interpret evolutionary findings and finalize documentation (`REPORT.md`, Colab notebook).

### Resume Summary Example

> **Comparative Bioinformatics Analysis of Bacterial 16S rRNA Sequences** | *Python, Biopython, NCBI Entrez, BLAST, Google Colab*
>
> - Retrieved and validated near-full-length RefSeq 16S rRNA sequences (`1,527`–`1,552 bp`) across five Gram-positive and Gram-negative bacterial species using NCBI Entrez.
> - Implemented automated nucleotide composition, GC content, pairwise BLAST-style vs. global alignment, and UPGMA-guided progressive multiple sequence alignment workflows in Python/Biopython.
> - Calculated Jukes-Cantor (`JC69`) evolutionary distances, mapped conserved vs. hypervariable (`V1–V9`) regions via Shannon entropy, and generated Neighbor-Joining/UPGMA phylogenetic trees and heatmaps.
