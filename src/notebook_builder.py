"""Generate an interactive, Google Colab-ready Jupyter Notebook for the 16S rRNA project."""

from __future__ import annotations

from pathlib import Path

import nbformat as nbf

from src.config import NOTEBOOKS_DIR, ensure_project_dirs


def build_colab_notebook() -> Path:
    """Create notebooks/bacterial_16s_rrna_analysis.ipynb and validate its nbformat schema."""
    ensure_project_dirs()
    nb = nbf.v4.new_notebook()
    nb["metadata"]["kernelspec"] = {
        "display_name": "Python 3",
        "language": "python",
        "name": "python3",
    }
    nb["metadata"]["colab"] = {
        "name": "Bacterial_16S_rRNA_Comparative_Analysis.ipynb",
        "provenance": [],
    }

    cells = [
        nbf.v4.new_markdown_cell(
            "# Comparative Bioinformatics Analysis of 16S rRNA Gene Sequences in Selected Bacterial Species Using BLAST and Python\n\n"
            "This interactive notebook implements the complete B.Sc. Biotechnology computational biology workflow using **real NCBI RefSeq 16S rRNA sequences**, **Biopython**, **BLASTn**, **Clustal Omega**, and **phylogenetic tree construction**.\n\n"
            "### Target Bacterial Species\n"
            "| Species | Gram Stain | Phylum | Family | NCBI RefSeq Accession |\n"
            "| :--- | :--- | :--- | :--- | :--- |\n"
            "| *Escherichia coli* (K-12 MG1655) | Gram-negative | Pseudomonadota | Enterobacteriaceae | `NR_102804.1` |\n"
            "| *Salmonella enterica* (ATCC 13311) | Gram-negative | Pseudomonadota | Enterobacteriaceae | `NR_119108.1` |\n"
            "| *Pseudomonas aeruginosa* (DSM 50071) | Gram-negative | Pseudomonadota | Pseudomonadaceae | `NR_117678.1` |\n"
            "| *Bacillus subtilis* (IAM 12118) | Gram-positive | Bacillota | Bacillaceae | `NR_112116.2` |\n"
            "| *Staphylococcus aureus* (ATCC 12600) | Gram-positive | Bacillota | Staphylococcaceae | `NR_118997.2` |"
        ),
        nbf.v4.new_code_cell(
            "# Step 0: Install required bioinformatics libraries (for Google Colab / fresh environments)\n"
            "# Uncomment the line below when running in Google Colab:\n"
            "# !pip install -q biopython pandas numpy matplotlib seaborn scipy requests\n\n"
            "import math\n"
            "import os\n"
            "import tempfile\n"
            "import time\n"
            "from collections import Counter\n"
            "from pathlib import Path\n\n"
            "os.environ.setdefault('MPLCONFIGDIR', os.path.join(tempfile.gettempdir(), 'mplconfig_16s_rrna'))\n\n"
            "import matplotlib.pyplot as plt\n"
            "import numpy as np\n"
            "import pandas as pd\n"
            "import requests\n"
            "import seaborn as sns\n"
            "from Bio import AlignIO, Entrez, Phylo, SeqIO\n"
            "from Bio.Align import PairwiseAligner\n"
            "from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor\n"
            "from Bio.SeqUtils import gc_fraction\n\n"
            "sns.set_theme(style='whitegrid')\n"
            "Entrez.email = 'bioinformatics.student@example.org'\n"
            "print('Environment ready!')"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 1: Retrieve Real 16S rRNA Sequences from NCBI\n"
            "We retrieve near-full-length RefSeq 16S rRNA records directly via NCBI Entrez (`efetch`), or load local FASTA files if running inside this repository."
        ),
        nbf.v4.new_code_cell(
            "SPECIES_CONFIG = [\n"
            "    ('E_coli', 'Escherichia coli', 'NR_102804.1', 'Gram-negative'),\n"
            "    ('S_enterica', 'Salmonella enterica', 'NR_119108.1', 'Gram-negative'),\n"
            "    ('P_aeruginosa', 'Pseudomonas aeruginosa', 'NR_117678.1', 'Gram-negative'),\n"
            "    ('B_subtilis', 'Bacillus subtilis', 'NR_112116.2', 'Gram-positive'),\n"
            "    ('S_aureus', 'Staphylococcus aureus', 'NR_118997.2', 'Gram-positive'),\n"
            "]\n\n"
            "fasta_dir = Path('fasta_downloads')\n"
            "records = {}\n"
            "for short_id, species, acc, gram in SPECIES_CONFIG:\n"
            "    local_repo_matches = list(Path('../data/raw/fasta').glob(f'*{acc}.fasta')) if Path('../data/raw/fasta').exists() else []\n"
            "    target_file = local_repo_matches[0] if local_repo_matches else (fasta_dir / f'{short_id}_{acc}.fasta')\n"
            "    if not target_file.exists():\n"
            "        fasta_dir.mkdir(exist_ok=True)\n"
            "        with Entrez.efetch(db='nuccore', id=acc, rettype='fasta', retmode='text') as handle:\n"
            "            target_file.write_text(handle.read(), encoding='utf-8')\n"
            "        time.sleep(0.4)\n"
            "    rec = SeqIO.read(str(target_file), 'fasta')\n"
            "    rec.id = short_id\n"
            "    records[short_id] = (species, acc, gram, rec)\n"
            "    print(f'{species:24s} | {acc} | {len(rec.seq):4d} bp | {gram}')"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 2: Nucleotide Composition & GC Content Analysis\n"
            "We apply the standard formula:\n"
            "$$GC\\% = \\frac{G + C}{A + T + G + C} \\times 100$$\n"
            "using Biopython's `gc_fraction()` alongside base counts."
        ),
        nbf.v4.new_code_cell(
            "comp_rows = []\n"
            "for short_id, (species, acc, gram, rec) in records.items():\n"
            "    seq = rec.seq.upper()\n"
            "    s = str(seq)\n"
            "    a, t, g, c = s.count('A'), s.count('T'), s.count('G'), s.count('C')\n"
            "    total = a + t + g + c\n"
            "    comp_rows.append({\n"
            "        'Species': species,\n"
            "        'Short_ID': short_id,\n"
            "        'Accession': acc,\n"
            "        'Gram_Stain': gram,\n"
            "        'Length_bp': len(seq),\n"
            "        'A_pct': round(a / total * 100, 2),\n"
            "        'T_pct': round(t / total * 100, 2),\n"
            "        'G_pct': round(g / total * 100, 2),\n"
            "        'C_pct': round(c / total * 100, 2),\n"
            "        'GC_pct': round(gc_fraction(seq) * 100, 2),\n"
            "    })\n\n"
            "comp_df = pd.DataFrame(comp_rows)\n"
            "display(comp_df)\n\n"
            "fig, ax = plt.subplots(figsize=(9, 4.5))\n"
            "palette = {'Gram-negative': '#1f77b4', 'Gram-positive': '#d62728'}\n"
            "ordered = comp_df.sort_values('GC_pct', ascending=False)\n"
            "sns.barplot(data=ordered, x='GC_pct', y='Species', hue='Gram_Stain', dodge=False, palette=palette, ax=ax)\n"
            "ax.set_xlim(0, 65)\n"
            "ax.set_xlabel('GC Content (%)')\n"
            "ax.set_title('16S rRNA GC Content Comparison Across Five Bacterial Species')\n"
            "for i, val in enumerate(ordered['GC_pct']):\n"
            "    ax.text(val + 0.6, i, f'{val:.2f}%', va='center', fontweight='bold')\n"
            "plt.tight_layout()\n"
            "plt.show()"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 3: Pairwise BLAST-Style Local vs. Global Sequence Alignment\n"
            "Because BLAST performs **local alignment**, its percent identity reflects the best-matching conserved core and can differ from full-length **global alignment** identity. Here we compute both for all 10 unique species pairs."
        ),
        nbf.v4.new_code_cell(
            "local_aligner = PairwiseAligner(mode='local', match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)\n"
            "global_aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-1)\n\n"
            "ids = list(records.keys())\n"
            "pair_rows = []\n"
            "for i in range(len(ids)):\n"
            "    for j in range(i + 1, len(ids)):\n"
            "        id_a, id_b = ids[i], ids[j]\n"
            "        seq_a = str(records[id_a][3].seq).upper()\n"
            "        seq_b = str(records[id_b][3].seq).upper()\n"
            "        loc = local_aligner.align(seq_a, seq_b)[0]\n"
            "        loc_c = loc.counts()\n"
            "        loc_id = loc_c.identities / len(loc[0]) * 100\n"
            "        glob = global_aligner.align(seq_a, seq_b)[0]\n"
            "        glob_c = glob.counts()\n"
            "        glob_id = glob_c.identities / len(glob[0]) * 100\n"
            "        pair_rows.append({\n"
            "            'Pair': f'{id_a} vs {id_b}',\n"
            "            'Local_BLAST_Identity_pct': round(loc_id, 2),\n"
            "            'Global_Identity_pct': round(glob_id, 2),\n"
            "            'Local_Align_Len': len(loc[0]),\n"
            "            'Local_Gaps': int(loc_c.internal_gaps),\n"
            "        })\n\n"
            "pair_df = pd.DataFrame(pair_rows).sort_values('Local_BLAST_Identity_pct', ascending=False)\n"
            "display(pair_df)"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 4: Multiple Sequence Alignment & Similarity Heatmap\n"
            "Next we load the multiple sequence alignment (`aligned_16s_rrna.fasta`) or compute a UPGMA-guided progressive alignment directly in Python, then calculate pairwise identity and Jukes-Cantor (`JC69`) evolutionary distances over comparable non-gap alignment columns."
        ),
        nbf.v4.new_code_cell(
            "cached_msa = Path('../results/alignment/aligned_16s_rrna.fasta')\n"
            "if cached_msa.exists():\n"
            "    alignment = AlignIO.read(str(cached_msa), 'fasta')\n"
            "else:\n"
            "    from Bio.Align import MultipleSeqAlignment\n"
            "    from Bio.Seq import Seq\n"
            "    from Bio.SeqRecord import SeqRecord\n"
            "    # Standalone Colab UPGMA-guided progressive aligner using Biopython PairwiseAligner\n"
            "    def _cons(seqs):\n"
            "        return ''.join(Counter(b for b in col if b != '-').most_common(1)[0][0] if any(b != '-' for b in col) else 'N' for col in zip(*seqs))\n"
            "    def _merge(pa, pb):\n"
            "        aln = global_aligner.align(_cons([s for _, s in pa]), _cons([s for _, s in pb]))[0]\n"
            "        na, nb = [[] for _ in pa], [[] for _ in pb]\n"
            "        ia = ib = 0\n"
            "        for ca, cb in zip(str(aln[0]), str(aln[1])):\n"
            "            if ca == '-':\n"
            "                for x in na: x.append('-')\n"
            "            else:\n"
            "                for k, (_, s) in enumerate(pa): na[k].append(s[ia])\n"
            "                ia += 1\n"
            "            if cb == '-':\n"
            "                for x in nb: x.append('-')\n"
            "            else:\n"
            "                for k, (_, s) in enumerate(pb): nb[k].append(s[ib])\n"
            "                ib += 1\n"
            "        return [(pid, ''.join(c)) for (pid, _), c in zip(pa, na)] + [(pid, ''.join(c)) for (pid, _), c in zip(pb, nb)]\n"
            "    clusters = {i: [(sid, str(records[sid][3].seq).upper())] for i, sid in enumerate(ids)}\n"
            "    sizes = {i: 1 for i in range(len(ids))}\n"
            "    dist = {}\n"
            "    for i in range(len(ids)):\n"
            "        for j in range(i + 1, len(ids)):\n"
            "            a = global_aligner.align(clusters[i][0][1], clusters[j][0][1])[0]\n"
            "            dist[(i, j)] = dist[(j, i)] = 1.0 - a.counts().identities / len(a[0])\n"
            "    nid = len(ids)\n"
            "    while len(clusters) > 1:\n"
            "        ks = sorted(clusters)\n"
            "        ka, kb = min(((ks[i], ks[j]) for i in range(len(ks)) for j in range(i + 1, len(ks))), key=lambda p: dist[p])\n"
            "        merged = _merge(clusters.pop(ka), clusters.pop(kb))\n"
            "        sa, sb = sizes[ka], sizes[kb]\n"
            "        for kc in clusters:\n"
            "            dist[(nid, kc)] = dist[(kc, nid)] = (dist[(ka, kc)] * sa + dist[(kb, kc)] * sb) / (sa + sb)\n"
            "        clusters[nid], sizes[nid] = merged, sa + sb\n"
            "        nid += 1\n"
            "    final_map = dict(next(iter(clusters.values())))\n"
            "    alignment = MultipleSeqAlignment([SeqRecord(Seq(final_map[sid]), id=sid) for sid in ids])\n\n"
            "labels = [rec.id for rec in alignment]\n"
            "seqs = [str(rec.seq).upper() for rec in alignment]\n"
            "n = len(seqs)\n"
            "id_mat = np.eye(n) * 100.0\n"
            "jc_mat = np.zeros((n, n))\n"
            "for i in range(n):\n"
            "    for j in range(i + 1, n):\n"
            "        comp = [(a, b) for a, b in zip(seqs[i], seqs[j]) if a != '-' and b != '-']\n"
            "        matches = sum(1 for a, b in comp if a == b)\n"
            "        pct = matches / len(comp) * 100.0\n"
            "        p = 1.0 - matches / len(comp)\n"
            "        jc = -0.75 * math.log(1.0 - (4.0 / 3.0) * min(p, 0.749))\n"
            "        id_mat[i, j] = id_mat[j, i] = round(pct, 2)\n"
            "        jc_mat[i, j] = jc_mat[j, i] = round(jc, 5)\n\n"
            "id_df = pd.DataFrame(id_mat, index=labels, columns=labels)\n"
            "jc_df = pd.DataFrame(jc_mat, index=labels, columns=labels)\n\n"
            "fig, ax = plt.subplots(figsize=(7, 5.5))\n"
            "sns.heatmap(id_df, annot=True, fmt='.2f', cmap='YlGnBu', vmin=70, vmax=100, ax=ax)\n"
            "ax.set_title('16S rRNA Pairwise Sequence Identity (%)')\n"
            "plt.tight_layout()\n"
            "plt.show()"
        ),
        nbf.v4.new_markdown_cell(
            "## Step 5: Phylogenetic Tree Reconstruction (Neighbor-Joining & UPGMA)\n"
            "Using the Jukes-Cantor evolutionary distance matrix, we reconstruct Neighbor-Joining and UPGMA phylogenetic trees to visualize evolutionary clustering across Gram-negative Gammaproteobacteria and Gram-positive Bacillota."
        ),
        nbf.v4.new_code_cell(
            "lower_tri = [[float(jc_df.iloc[i, j]) for j in range(i + 1)] for i in range(len(labels))]\n"
            "dm = DistanceMatrix(names=labels, matrix=lower_tri)\n"
            "constructor = DistanceTreeConstructor()\n"
            "nj_tree = constructor.nj(dm)\n"
            "for clade in nj_tree.get_nonterminals():\n"
            "    if clade.name and clade.name.startswith('Inner'):\n"
            "        clade.name = None\n\n"
            "fig, ax = plt.subplots(figsize=(8.5, 4.8))\n"
            "Phylo.draw(nj_tree, axes=ax, do_show=False)\n"
            "x_min, x_max = ax.get_xlim()\n"
            "ax.set_xlim(x_min, x_max + (x_max - x_min) * 0.25)\n"
            "ax.set_title('Neighbor-Joining Phylogenetic Tree (16S rRNA, JC69 Distance)')\n"
            "ax.set_xlabel('Evolutionary Distance (substitutions/site)')\n"
            "plt.tight_layout()\n"
            "plt.show()"
        ),
    ]

    nb["cells"] = cells
    nbf.validate(nb)
    out_path = NOTEBOOKS_DIR / "bacterial_16s_rrna_analysis.ipynb"
    with out_path.open("w", encoding="utf-8") as handle:
        nbf.write(nb, handle)
    return out_path
