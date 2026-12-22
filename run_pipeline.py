"""End-to-end CLI pipeline for comparative 16S rRNA bacterial DNA bioinformatics."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.blast_analysis import compute_pairwise_blast_comparisons, run_ncbi_remote_blastn
from src.config import BLAST_DIR, ensure_project_dirs
from src.msa_analysis import compute_msa_conservation, run_multiple_sequence_alignment
from src.ncbi_fetch import fetch_species_sequences, load_species_records
from src.phylogeny import build_phylogenetic_trees, compute_msa_pairwise_matrices
from src.sequence_metrics import analyze_all_compositions
from src.visualizations import (
    plot_conservation_profile,
    plot_local_vs_global_identity,
    plot_nucleotide_composition_and_gc,
    plot_phylogenetic_trees,
    plot_similarity_and_distance_heatmaps,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Comparative Bioinformatics Analysis of 16S rRNA Gene Sequences in Five Bacteria."
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Force re-download of FASTA and GenBank records from NCBI Entrez.",
    )
    parser.add_argument(
        "--run-msa",
        action="store_true",
        help="Force re-submission of sequences to EMBL-EBI Clustal Omega REST API.",
    )
    parser.add_argument(
        "--ncbi-blast",
        action="store_true",
        help="Submit sequences to live NCBI BLASTn (16S_ribosomal_RNA database).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    ensure_project_dirs()

    print("[1/6] Loading/fetching 16S rRNA sequences from NCBI...")
    metadata = fetch_species_sequences(force_download=args.download)
    records = load_species_records()
    for row in metadata:
        print(f"  - {row['species']} ({row['accession']}): {row['length_bp']} bp [{row['gram_stain']}]")

    print("[2/6] Calculating nucleotide composition & GC content...")
    comp_df = analyze_all_compositions(records)
    print(comp_df[["short_name", "length_bp", "gc_content_pct", "at_content_pct"]].to_string(index=False))

    print("[3/6] Computing pairwise BLAST-style local & global alignments...")
    pairwise_df, _, _ = compute_pairwise_blast_comparisons(records)
    print(
        pairwise_df[["short_a", "short_b", "local_identity_pct", "global_full_identity_pct", "local_gaps"]]
        .head(5)
        .to_string(index=False)
    )

    batch_xml = BLAST_DIR / "ncbi_blastn_batch.xml"
    if args.ncbi_blast or batch_xml.exists():
        print("[3b/6] Processing NCBI BLASTn (16S_ribosomal_RNA) results...")
        hits_df = run_ncbi_remote_blastn(records, force_run=args.ncbi_blast)
        print(f"  - Parsed {len(hits_df)} NCBI BLASTn top hits.")
    else:
        print("[3b/6] Skipping remote NCBI BLASTn (pass --ncbi-blast to query NCBI BLAST servers).")

    print("[4/6] Running / loading Multiple Sequence Alignment...")
    alignment, msa_method = run_multiple_sequence_alignment(force_run=args.run_msa)
    msa_summary, profile_df = compute_msa_conservation(alignment)
    print(
        f"  - Method: {msa_method} | Aligned length: {msa_summary['alignment_length_bp']} bp | "
        f"Strictly conserved: {msa_summary['strictly_conserved_pct']}%"
    )

    print("[5/6] Computing evolutionary distances & phylogenetic trees (NJ & UPGMA)...")
    msa_id_df, _, jc69_df = compute_msa_pairwise_matrices(alignment)
    phylo = build_phylogenetic_trees(alignment, jc69_df=jc69_df)
    print(f"  - NJ Newick: {phylo['nj_newick']}")

    print("[6/6] Generating publication-grade figures...")
    figs = [
        plot_nucleotide_composition_and_gc(comp_df),
        plot_similarity_and_distance_heatmaps(msa_id_df, jc69_df),
        plot_phylogenetic_trees(phylo["nj_tree"], phylo["upgma_tree"]),
        plot_conservation_profile(profile_df),
        plot_local_vs_global_identity(pairwise_df),
    ]
    for fig in figs:
        print(f"  - Saved {fig.name}")

    print("\nPipeline completed successfully.")


if __name__ == "__main__":
    main()
