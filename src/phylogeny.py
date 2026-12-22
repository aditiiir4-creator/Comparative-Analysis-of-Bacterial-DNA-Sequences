"""Pairwise MSA identity, evolutionary distance matrices, and phylogenetic trees."""

from __future__ import annotations

import math
from typing import Any

import pandas as pd
from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceMatrix, DistanceTreeConstructor

from src.config import PHYLOGENY_DIR, TABLES_DIR, ensure_project_dirs


def compute_msa_pairwise_matrices(
    alignment: MultipleSeqAlignment,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compute pairwise MSA % identity, p-distance, and Jukes-Cantor (JC69) distance matrices.

    Identity is computed strictly over comparable non-gap aligned positions
    (positions where neither sequence has a gap '-'), avoiding artificial inflation
    or deflation from terminal/internal alignment gaps.
    """
    ensure_project_dirs()
    labels = [rec.id for rec in alignment]
    seqs = [str(rec.seq).upper() for rec in alignment]
    n = len(seqs)
    aln_len = len(seqs[0]) if seqs else 0

    identity_mat = [[0.0] * n for _ in range(n)]
    pdist_mat = [[0.0] * n for _ in range(n)]
    jc69_mat = [[0.0] * n for _ in range(n)]

    for i in range(n):
        for j in range(i, n):
            if i == j:
                identity_mat[i][j] = 100.0
                pdist_mat[i][j] = 0.0
                jc69_mat[i][j] = 0.0
                continue

            comparable = 0
            identical = 0
            for k in range(aln_len):
                b1 = seqs[i][k]
                b2 = seqs[j][k]
                if b1 == "-" or b2 == "-":
                    continue
                comparable += 1
                if b1 == b2:
                    identical += 1

            pct_id = (identical / comparable * 100.0) if comparable else 0.0
            p_dist = 1.0 - (identical / comparable) if comparable else 1.0
            # Jukes-Cantor one-parameter correction: d = -3/4 * ln(1 - 4/3 * p)
            bounded_p = min(p_dist, 0.749)
            jc_dist = -0.75 * math.log(1.0 - (4.0 / 3.0) * bounded_p)

            identity_mat[i][j] = identity_mat[j][i] = round(pct_id, 2)
            pdist_mat[i][j] = pdist_mat[j][i] = round(p_dist, 5)
            jc69_mat[i][j] = jc69_mat[j][i] = round(jc_dist, 5)

    id_df = pd.DataFrame(identity_mat, index=labels, columns=labels)
    pdist_df = pd.DataFrame(pdist_mat, index=labels, columns=labels)
    jc69_df = pd.DataFrame(jc69_mat, index=labels, columns=labels)

    id_df.to_csv(TABLES_DIR / "msa_pairwise_identity.csv")
    pdist_df.to_csv(TABLES_DIR / "evolutionary_p_distance.csv")
    jc69_df.to_csv(TABLES_DIR / "evolutionary_jc69_distance.csv")
    return id_df, pdist_df, jc69_df


def _df_to_biopython_dm(dist_df: pd.DataFrame) -> DistanceMatrix:
    """Convert a symmetric square pandas DataFrame into a Biopython lower-triangular DistanceMatrix."""
    names = list(dist_df.index)
    lower_tri: list[list[float]] = []
    for i in range(len(names)):
        row = [float(dist_df.iloc[i, j]) for j in range(i + 1)]
        lower_tri.append(row)
    return DistanceMatrix(names=names, matrix=lower_tri)


def build_phylogenetic_trees(
    alignment: MultipleSeqAlignment,
    jc69_df: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Construct Neighbor-Joining and UPGMA phylogenetic trees and save Newick files."""
    ensure_project_dirs()
    if jc69_df is None:
        _, _, jc69_df = compute_msa_pairwise_matrices(alignment)

    # Also compute Biopython's built-in identity distance matrix for cross-verification
    calculator = DistanceCalculator("identity")
    biopython_dm = calculator.get_distance(alignment)

    jc_dm = _df_to_biopython_dm(jc69_df)
    constructor = DistanceTreeConstructor()

    nj_tree = constructor.nj(jc_dm)
    upgma_tree = constructor.upgma(jc_dm)

    # Remove synthetic "Inner*" labels on internal nodes for cleaner visualization, keeping branch lengths
    for tree in (nj_tree, upgma_tree):
        for clade in tree.get_nonterminals():
            if clade.name and clade.name.startswith("Inner"):
                clade.name = None

    nj_path = PHYLOGENY_DIR / "16s_nj_tree.nwk"
    upgma_path = PHYLOGENY_DIR / "16s_upgma_tree.nwk"
    Phylo.write(nj_tree, str(nj_path), "newick")
    Phylo.write(upgma_tree, str(upgma_path), "newick")

    # Save Biopython identity distance matrix as CSV for reference
    bp_labels = biopython_dm.names
    bp_rows = []
    for i, name in enumerate(bp_labels):
        bp_rows.append([round(biopython_dm[name, other], 5) for other in bp_labels])
    pd.DataFrame(bp_rows, index=bp_labels, columns=bp_labels).to_csv(
        TABLES_DIR / "biopython_identity_distance.csv"
    )

    return {
        "nj_tree": nj_tree,
        "upgma_tree": upgma_tree,
        "nj_newick": nj_path.read_text(encoding="utf-8").strip(),
        "upgma_newick": upgma_path.read_text(encoding="utf-8").strip(),
    }
