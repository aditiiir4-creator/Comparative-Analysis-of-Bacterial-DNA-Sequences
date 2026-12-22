# Comparative Bioinformatics Analysis of 16S rRNA Gene Sequences in Selected Bacterial Species Using BLAST and Python

**Project Type:** Computer-Based Biotechnology & Bioinformatics Research Project  
**Organisms Studied:** *Escherichia coli*, *Salmonella enterica*, *Pseudomonas aeruginosa*, *Bacillus subtilis*, and *Staphylococcus aureus*  
**Primary Tools:** NCBI RefSeq Nucleotide Database, Python 3.12, Biopython (`Bio.SeqIO`, `Bio.Align`, `Bio.Phylo`), Pandas, Matplotlib, Seaborn  

---

## Abstract

The 16S ribosomal RNA (16S rRNA) gene is the gold-standard molecular marker for bacterial taxonomy and phylogeny because it combines universally conserved structural regions with hypervariable diagnostic segments (V1–V9). In this study, near-full-length NCBI RefSeq 16S rRNA gene sequences (`1,527`–`1,552 bp`) were retrieved for five clinically and industrially significant bacterial species spanning two major bacterial phyla and both Gram-stain phenotypes: *Escherichia coli* (`NR_102804.1`), *Salmonella enterica* (`NR_119108.1`), and *Pseudomonas aeruginosa* (`NR_117678.1`) (Gram-negative, Pseudomonadota), alongside *Bacillus subtilis* (`NR_112116.2`) and *Staphylococcus aureus* (`NR_118997.2`) (Gram-positive, Bacillota).

Using Python and Biopython, nucleotide composition, GC content, pairwise local (BLASTn-style) and global alignments, UPGMA-guided progressive multiple sequence alignment (MSA), sliding-window Shannon entropy, Jukes-Cantor (`JC69`) evolutionary distances, and Neighbor-Joining / UPGMA phylogenetic trees were computed. GC content ranged from `51.03%` (*S. aureus*) to `55.10%` (*B. subtilis*), with all three Gram-negative species clustering tightly around `54.29%`–`54.35%`. Across the `1,569 bp` multiple sequence alignment, `1,083` columns (`69.02%`) were strictly conserved across all five species, while variability peaked cleanly inside canonical hypervariable regions such as V3 (`67.2%` conservation; `0.7012 bits` Shannon entropy) and V2 (`67.6%` conservation). Pairwise MSA identity was highest between the Enterobacteriaceae sister taxa *E. coli* and *S. enterica* (`97.07%`, `JC69 = 0.02986`), intermediate between the two Bacillota species *B. subtilis* and *S. aureus* (`92.02%`, `JC69 = 0.08439`), moderate between *P. aeruginosa* and Enterobacteriaceae (`85.85%`–`86.54%`), and lowest across the Gram-negative/Gram-positive phylum boundary (`78.96%`–`81.04%`). Both Neighbor-Joining and UPGMA phylogenies accurately recovered the taxonomic hierarchy of these five bacteria.

---

## 1. Introduction

Deoxyribonucleic acid (DNA) encodes hereditary information using four nitrogenous bases: **Adenine (A)**, **Thymine (T)**, **Guanine (G)**, and **Cytosine (C)**. While whole bacterial genomes vary dramatically in size and gene content, essential housekeeping genes evolve slowly and preserve measurable signatures of common ancestry.

Among all bacterial phylogenetic markers, the **16S ribosomal RNA (16S rRNA)** gene (~1,500 bp encoding the RNA component of the 30S small ribosomal subunit) is the most widely adopted target for bacterial identification and evolutionary classification because:
1. It is **universally present** in bacteria due to its indispensable role in protein translation.
2. It exhibits an alternating mosaic of **conserved regions** (enabling universal PCR primers and cross-species alignment) and **nine hypervariable regions (V1–V9)** (providing species- and genus-level taxonomic discrimination).
3. Curated, type-strain-verified sequences are freely accessible through the **NCBI RefSeq Targeted Loci** database.

This study compares five well-characterized bacterial species representing distinct cell-wall architectures, morphologies, and evolutionary lineages:
- **Gram-negative Pseudomonadota (Class Gammaproteobacteria):** *Escherichia coli* (Enterobacteriaceae), *Salmonella enterica* (Enterobacteriaceae), and *Pseudomonas aeruginosa* (Pseudomonadaceae).
- **Gram-positive Bacillota / Firmicutes (Class Bacilli):** *Bacillus subtilis* (Bacillaceae) and *Staphylococcus aureus* (Staphylococcaceae).

---

## 2. Research Objectives

1. Retrieve curated, near-full-length 16S rRNA gene sequences for five bacterial species from the NCBI Nucleotide (RefSeq) database with documented accession provenance.
2. Calculate sequence lengths, base counts (`A`, `T`, `G`, `C`), purine/pyrimidine ratios, and GC content percentages using Biopython.
3. Compare sequences using both local BLASTn-style alignment and full-length global alignment to demonstrate how local alignment metrics differ from full-length sequence similarity.
4. Perform a multiple sequence alignment (MSA) across all five 16S rRNA genes and map conserved vs. hypervariable (`V1–V9`) regions using sliding-window Shannon entropy.
5. Reconstruct pairwise evolutionary distances (`p-distance` and Jukes-Cantor `JC69`) and phylogenetic trees (Neighbor-Joining and UPGMA).
6. Generate publication-quality visualizations and interpret the biological and evolutionary relationships among the selected bacteria.

---

## 3. Materials and Methods

### 3.1 Sequence Retrieval & Dataset Provenance

Sequences were retrieved programmatically from NCBI Entrez (`nuccore`) in both FASTA and GenBank formats via [src/ncbi_fetch.py](src/ncbi_fetch.py) and stored in [data/raw/fasta/](data/raw/fasta/) and [data/raw/genbank/](data/raw/genbank/).

| Species | Strain | Gram Stain | Phylum / Family | NCBI Accession | Length (bp) | Record Completeness |
| :--- | :--- | :--- | :--- | :--- | :---: | :--- |
| *Escherichia coli* | K-12 substr. MG1655 | Gram-negative | Pseudomonadota / Enterobacteriaceae | [`NR_102804.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_102804.1) | 1,542 | Complete sequence |
| *Salmonella enterica* | serovar Typhimurium ATCC 13311 | Gram-negative | Pseudomonadota / Enterobacteriaceae | [`NR_119108.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_119108.1) | 1,539 | Near-full-length (6 `N` bases) |
| *Pseudomonas aeruginosa* | DSM 50071 | Gram-negative | Pseudomonadota / Pseudomonadaceae | [`NR_117678.1`](https://www.ncbi.nlm.nih.gov/nuccore/NR_117678.1) | 1,527 | Near-full-length |
| *Bacillus subtilis* | IAM 12118 | Gram-positive | Bacillota / Bacillaceae | [`NR_112116.2`](https://www.ncbi.nlm.nih.gov/nuccore/NR_112116.2) | 1,550 | Complete sequence |
| *Staphylococcus aureus* | ATCC 12600 | Gram-positive | Bacillota / Staphylococcaceae | [`NR_118997.2`](https://www.ncbi.nlm.nih.gov/nuccore/NR_118997.2) | 1,552 | Complete sequence |

### 3.2 Nucleotide Composition & GC Content

Base composition and GC content were computed via `Bio.SeqIO` and `Bio.SeqUtils.gc_fraction` in [src/sequence_metrics.py](src/sequence_metrics.py):

$$\text{GC\%} = \frac{G + C}{A + T + G + C} \times 100$$

Note that *S. enterica* (`NR_119108.1`) contains `6` ambiguous `N` residues (`1,533` canonical bases out of `1,539 bp`), which Biopython's `gc_fraction()` excludes from the denominator so GC percentage reflects unambiguous nucleotide composition accurately.

### 3.3 Pairwise Local (BLAST-Style) vs. Global Alignment

All $\binom{5}{2} = 10$ unique species pairs were aligned in [src/blast_analysis.py](src/blast_analysis.py) using Biopython's `PairwiseAligner`:
- **Local (BLASTn-style) alignment:** `mode="local"`, match `+2`, mismatch `-3`, gap open `-5`, gap extend `-2`. Percent identity is computed over the aligned local HSP columns (`identities / local_align_len * 100`).
- **Global (Needleman-Wunsch) alignment:** `mode="global"`, match `+2`, mismatch `-1`, gap open `-5`, gap extend `-1`, reporting full-length identity including gaps (`identities / global_align_len * 100`) and ungapped comparable identity.

### 3.4 Multiple Sequence Alignment & Conservation Profiling

All five sequences were aligned jointly in [src/msa_analysis.py](src/msa_analysis.py) using an UPGMA-guided progressive profile aligner built on `Bio.Align.PairwiseAligner` with leave-one-out iterative refinement, exported to [results/alignment/aligned_16s_rrna.fasta](results/alignment/aligned_16s_rrna.fasta) and [results/alignment/aligned_16s_rrna.aln](results/alignment/aligned_16s_rrna.aln). Sliding-window conservation (`50 bp` window, `10 bp` step) and column Shannon entropy ($H = -\sum_{b \in \{A,T,G,C\}} p_b \log_2 p_b$) were calculated and mapped against reference bacterial 16S rRNA hypervariable regions (`V1–V9`).

### 3.5 Evolutionary Distance & Phylogenetic Reconstruction

Using [src/phylogeny.py](src/phylogeny.py), pairwise `p-distance` (fraction of differing non-gap nucleotides over comparable MSA columns) was corrected for multiple substitutions at the same site using the **Jukes-Cantor (JC69)** model:

$$d_{\text{JC69}} = -\frac{3}{4} \ln\left(1 - \frac{4}{3}p\right)$$

Both **Neighbor-Joining (NJ)** and **UPGMA** trees were reconstructed from the `JC69` matrix using `Bio.Phylo.TreeConstruction.DistanceTreeConstructor`.

---

## 4. Results

### 4.1 Nucleotide Composition and GC Content

Full results are stored in [results/tables/nucleotide_composition.csv](results/tables/nucleotide_composition.csv).

| Species | Length (bp) | A (%) | T (%) | G (%) | C (%) | GC Content (%) | AT Content (%) | Purine/Pyrimidine Ratio |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Bacillus subtilis* | 1,550 | 24.77 | 20.13 | 31.61 | 23.48 | **55.10** | 44.90 | 1.293 |
| *Escherichia coli* | 1,542 | 25.16 | 20.49 | 31.52 | 22.83 | **54.35** | 45.65 | 1.308 |
| *Salmonella enterica* | 1,539 | 25.44 | 20.22 | 31.57 | 22.77 | **54.34** | 45.66 | 1.326 |
| *Pseudomonas aeruginosa* | 1,527 | 25.15 | 20.56 | 31.57 | 22.72 | **54.29** | 45.71 | 1.310 |
| *Staphylococcus aureus* | 1,552 | 26.87 | 22.10 | 29.19 | 21.84 | **51.03** | 48.97 | 1.276 |

![Nucleotide Composition and GC Content](results/figures/fig1_nucleotide_composition_and_gc.png)

**Observations:**
- All five 16S rRNA genes exhibit a consistent **purine bias (`56.06%`–`57.01%` A+G)**, with Guanine (`29.19%`–`31.61%`) being the single most abundant nucleotide—a classic structural feature of bacterial rRNA stems and G·U wobble base pairs.
- The three Gram-negative Gammaproteobacteria (*E. coli*, *S. enterica*, *P. aeruginosa*) share nearly identical 16S GC content (`54.29%`–`54.35%`).
- Among the two Gram-positive Bacillota species, *S. aureus* shows the lowest GC content (`51.03%`, elevated `A = 26.87%` and `T = 22.10%`), whereas *B. subtilis* has the highest GC content (`55.10%`).

---

### 4.2 Pairwise Local (BLAST-Style) vs. Global Alignment

Full metrics for all 10 pairs are stored in [results/tables/pairwise_blast_comparison.csv](results/tables/pairwise_blast_comparison.csv) and alignment excerpts in [results/blast/blast_alignment_excerpts.txt](results/blast/blast_alignment_excerpts.txt).

| Pair | Local Score | Local Align Len (bp) | Local Gaps | Local Identity (%) | Global Full Identity (%) | Query Coverage (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| *E. coli* vs *S. enterica* | 2836.0 | 1,542 | 4 | **96.89** | **96.69** | 99.94 / 100.0 |
| *B. subtilis* vs *S. aureus* | 2485.0 | 1,558 | 15 | **92.17** | **91.90** | 100.0 / 99.94 |
| *E. coli* vs *P. aeruginosa* | 2027.0 | 1,544 | 30 | **86.72** | **85.35** | 99.35 / 99.93 |
| *S. enterica* vs *P. aeruginosa* | 1974.0 | 1,543 | 30 | **86.13** | **84.75** | 99.42 / 99.93 |
| *P. aeruginosa* vs *B. subtilis* | 1528.0 | 1,563 | 58 | **80.23** | **78.93** | 100.0 / 99.42 |
| *P. aeruginosa* vs *S. aureus* | 1474.0 | 1,566 | 62 | **79.57** | **78.08** | 100.0 / 99.42 |
| *S. enterica* vs *B. subtilis* | 1427.0 | 1,585 | 96 | **78.80** | **77.44** | 99.55 / 99.48 |
| *E. coli* vs *B. subtilis* | 1423.0 | 1,584 | 92 | **78.66** | **77.37** | 99.48 / 99.48 |
| *S. enterica* vs *S. aureus* | 1413.0 | 1,579 | 76 | **78.53** | **77.68** | 99.74 / 99.68 |
| *E. coli* vs *S. aureus* | 1411.0 | 1,580 | 76 | **78.42** | **77.64** | 99.68 / 99.68 |

![Local vs Global Sequence Identity](results/figures/fig5_local_vs_global_identity.png)

**Methodological Note:** Local BLAST alignment systematically yields higher percent identity than full-length global alignment (by `+0.20%` to `+1.49%` across these pairs) because local alignment trims poorly conserved terminal overhangs and optimizes high-scoring local segments.

---

### 4.3 Multiple Sequence Alignment Similarity & Evolutionary Distances

Full matrices are saved in [results/tables/msa_pairwise_identity.csv](results/tables/msa_pairwise_identity.csv) and [results/tables/evolutionary_jc69_distance.csv](results/tables/evolutionary_jc69_distance.csv).

**Table 3A. Pairwise MSA Identity (%) over Comparable Non-Gap Positions**

| Species | *E. coli* | *S. enterica* | *P. aeruginosa* | *B. subtilis* | *S. aureus* |
| :--- | :---: | :---: | :---: | :---: | :---: |
| *E. coli* | 100.00 | **97.07** | 86.54 | 79.54 | 78.96 |
| *S. enterica* | **97.07** | 100.00 | 85.85 | 79.58 | 79.00 |
| *P. aeruginosa* | 86.54 | 85.85 | 100.00 | 81.04 | 79.70 |
| *B. subtilis* | 79.54 | 79.58 | 81.04 | 100.00 | **92.02** |
| *S. aureus* | 78.96 | 79.00 | 79.70 | **92.02** | 100.00 |

**Table 3B. Jukes-Cantor (`JC69`) Evolutionary Distance Matrix (substitutions/site)**

| Species | *E. coli* | *S. enterica* | *P. aeruginosa* | *B. subtilis* | *S. aureus* |
| :--- | :---: | :---: | :---: | :---: | :---: |
| *E. coli* | 0.00000 | **0.02986** | 0.14835 | 0.23890 | 0.24687 |
| *S. enterica* | **0.02986** | 0.00000 | 0.15686 | 0.23837 | 0.24634 |
| *P. aeruginosa* | 0.14835 | 0.15686 | 0.00000 | 0.21852 | 0.23678 |
| *B. subtilis* | 0.23890 | 0.23837 | 0.21852 | 0.00000 | **0.08439** |
| *S. aureus* | 0.24687 | 0.24634 | 0.23678 | **0.08439** | 0.00000 |

![Similarity and Evolutionary Distance Heatmaps](results/figures/fig2_sequence_similarity_heatmaps.png)

---

### 4.4 Conserved vs. Hypervariable Regions (`V1–V9`) Across the Alignment

Summary statistics from [results/tables/msa_summary.json](results/tables/msa_summary.json):
- **Total aligned length:** `1,569 bp`
- **Strictly conserved columns (100% identical across all 5 species):** `1,083` (`69.02%`)
- **Variable ungapped columns:** `417` (`26.58%`)
- **Gap-containing columns:** `69` (`4.40%`)
- **Mean column conservation:** `88.26%` | **Mean Shannon entropy:** `0.2800 bits`

![Conserved vs Hypervariable Regions](results/figures/fig4_conserved_vs_variable_regions.png)

As seen in the sliding-window profile ([results/tables/msa_conservation_profile.csv](results/tables/msa_conservation_profile.csv)), highly conserved regions exceed `98%` sequence conservation (e.g., around `~356 bp` at `98.4%`, `~816 bp` at `99.2%`, and `~956–976 bp` at `98.4%`), which correspond to standard universal bacterial PCR priming domains. Conversely, sequence variability spikes sharply inside the canonical hypervariable regions—most strongly in **V3** (`67.2%` conservation, `0.7012 bits` entropy around `476 bp`), **V2** (`67.6%` conservation around `206 bp`), and **V5/V9**.

---

### 4.5 Phylogenetic Analysis

Newick files are saved in [results/phylogeny/16s_nj_tree.nwk](results/phylogeny/16s_nj_tree.nwk) and [results/phylogeny/16s_upgma_tree.nwk](results/phylogeny/16s_upgma_tree.nwk):

- **Neighbor-Joining (NJ):** `((S_aureus:0.047895,B_subtilis:0.036495):0.1166375,(E_coli:0.012935,S_enterica:0.016925):0.0688575,P_aeruginosa:0.0688175):0;`
- **UPGMA:** `((S_aureus:0.042195,B_subtilis:0.042195):0.0753725,(P_aeruginosa:0.0763025,(S_enterica:0.01493,E_coli:0.01493):0.0613725):0.041265):0;`

![Phylogenetic Trees](results/figures/fig3_phylogenetic_trees.png)

---

## 5. Discussion & Biological Interpretation

1. **Enterobacteriaceae Sister Relationship (*E. coli* and *S. enterica*):**  
   *E. coli* and *S. enterica* exhibit the highest pairwise 16S rRNA identity (`97.07%` in MSA; `96.89%` local alignment) and smallest evolutionary distance (`JC69 = 0.02986`, with only `4` gaps across `1,542 bp`). This closely mirrors classical microbiology and taxonomy: both are facultatively anaerobic, rod-shaped Gram-negative bacilli belonging to family **Enterobacteriaceae** that diverged relatively recently (~100–150 million years ago).
2. **Intra-Class Divergence Within Gammaproteobacteria (*P. aeruginosa*):**  
   Although *Pseudomonas aeruginosa* is also a Gram-negative Gammaproteobacterium, it belongs to a separate order and family (Pseudomonadales / Pseudomonadaceae). Consequently, it shares intermediate 16S identity with *E. coli* (`86.54%`) and *S. enterica* (`85.85%`), forming the outgroup to the Enterobacteriaceae clade within the Pseudomonadota branch.
3. **Gram-Positive Bacillota Clustering (*B. subtilis* and *S. aureus*):**  
   Despite differing in cellular morphology (endospore-forming rod vs. clustered coccus) and GC content (`55.10%` vs. `51.03%`), *B. subtilis* and *S. aureus* share `92.02%` 16S rRNA identity (`JC69 = 0.08439`) and cluster cleanly as a distinct monophyletic clade in both NJ and UPGMA trees, reflecting their shared membership in phylum **Bacillota** (class **Bacilli**).
4. **Inter-Phylum Divergence:**  
   Comparing any Pseudomonadota species against any Bacillota species yields substantially lower identity (`78.96%`–`81.04%`, `JC69 = 0.21852`–`0.24687`) and many more insertion/deletion gaps (`58`–`96` gaps in pairwise local alignments), reflecting ancient evolutionary divergence between Gram-negative and Gram-positive lineages.
5. **Scientific Limitations of 16S rRNA Analysis:**  
   - **Local vs. Global Alignment:** BLAST's local alignment identity cannot be equated blindly to full-length gene similarity; comparing comparable aligned regions via MSA provides an unbiased evolutionary distance estimate.
   - **Taxonomic Resolution Ceiling:** While 16S rRNA cleanly resolves phyla, classes, families, and most genera here, closely related species (e.g., *E. coli* vs. *Shigella* spp. or *Bacillus cereus* group members) often share `>99%` 16S identity and require multi-locus sequence typing (MLST) or whole-genome Average Nucleotide Identity (ANI) for species/strain resolution.
   - **Sequence Quality Artifacts:** Real database records can contain ambiguous bases (e.g., `6` `N` characters in `NR_119108.1`), which must be handled consistently when computing GC content and pairwise identity.

---

## 6. Conclusion

This computational bioinformatics analysis successfully retrieved, validated, aligned, and compared real 16S rRNA gene sequences from five diverse bacterial species using NCBI RefSeq data, Python, and Biopython. Approximately `69.02%` of the aligned `1,569 bp` gene remained strictly conserved across all five organisms, providing a structural scaffold alongside hypervariable regions (`V1–V9`) that cleanly resolved taxonomic relationships at the family, class, and phylum levels.

---

## 7. References

1. National Center for Biotechnology Information (NCBI). *Prokaryotic 16S Ribosomal RNA RefSeq Targeted Loci Project (BioProject PRJNA33175)*. Accessions: `NR_102804.1`, `NR_119108.1`, `NR_117678.1`, `NR_112116.2`, `NR_118997.2`.
2. Cock, P. J. A., et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
3. Jukes, T. H., & Cantor, C. R. (1969). Evolution of protein molecules. In *Mammalian Protein Metabolism* (pp. 21–132). Academic Press.
4. Saitou, N., & Nei, M. (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees. *Molecular Biology and Evolution*, 4(4), 406–425.
5. Woese, C. R. (1987). Bacterial evolution. *Microbiological Reviews*, 51(2), 221–271.
