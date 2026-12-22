"""Automated unit and integration tests for the 16S rRNA bioinformatics pipeline."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pandas as pd
import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import src.blast_analysis as blast_mod
import src.msa_analysis as msa_mod
import src.phylogeny as phylo_mod
from src.blast_analysis import compute_pairwise_blast_comparisons
from src.config import (
    ALIGNMENT_DIR,
    FIGURES_DIR,
    PHYLOGENY_DIR,
    PROCESSED_DIR,
    RAW_FASTA_DIR,
    TABLES_DIR,
    TARGET_SPECIES,
    SpeciesTarget,
)
from src.msa_analysis import compute_msa_conservation
from src.phylogeny import build_phylogenetic_trees, compute_msa_pairwise_matrices
from src.sequence_metrics import compute_sequence_composition


def _make_target(key: str, short: str, species: str, gram: str, family: str) -> SpeciesTarget:
    return SpeciesTarget(
        key=key,
        species=species,
        short_name=short,
        accession=f"TEST_{key.upper()}",
        strain="Type strain",
        gram_stain=gram,
        phylum="Pseudomonadota" if gram == "Gram-negative" else "Bacillota",
        tax_class="Gammaproteobacteria" if gram == "Gram-negative" else "Bacilli",
        family=family,
        morphology="Rod",
        color="#000000",
    )


def test_sequence_composition_exact_counts_and_gc_formula():
    target = _make_target("ecoli", "E. coli", "Escherichia coli", "Gram-negative", "Enterobacteriaceae")
    rec = SeqRecord(Seq("AAAATTTTGGGGCCCC"), id="TEST_ECOLI")
    metrics = compute_sequence_composition(target, rec)

    assert metrics["length_bp"] == 16
    assert metrics["count_A"] == 4
    assert metrics["count_T"] == 4
    assert metrics["count_G"] == 4
    assert metrics["count_C"] == 4
    assert metrics["ambiguous_bp"] == 0
    assert metrics["gc_content_pct"] == 50.0
    assert metrics["gc_canonical_pct"] == 50.0
    assert metrics["at_content_pct"] == 50.0
    assert metrics["at_gc_ratio"] == 1.0
    assert metrics["purine_pyrimidine_ratio"] == 1.0


def test_pairwise_blast_local_vs_global_distinguishes_overhangs(monkeypatch, tmp_path):
    monkeypatch.setattr(blast_mod, "BLAST_DIR", tmp_path / "blast")
    monkeypatch.setattr(blast_mod, "TABLES_DIR", tmp_path / "tables")
    (tmp_path / "blast").mkdir()
    (tmp_path / "tables").mkdir()

    t1 = _make_target("a", "Sp A", "Species alpha", "Gram-negative", "Fam1")
    t2 = _make_target("b", "Sp B", "Species beta", "Gram-positive", "Fam2")
    core = "ATGCGTACGTTAGCTAGCATCGATCGATCGATCG"
    # Same conserved core, different flanking regions -> local identity should be 100%, global < 100%
    r1 = SeqRecord(Seq("AAAAAAAA" + core + "TTTTTTTT"), id="A")
    r2 = SeqRecord(Seq("CCCCCCCC" + core + "GGGGGGGG"), id="B")

    pairwise_df, local_mat, global_mat = compute_pairwise_blast_comparisons([(t1, r1), (t2, r2)])
    row = pairwise_df.iloc[0]

    assert row["local_identity_pct"] == 100.0
    assert row["global_full_identity_pct"] < row["local_identity_pct"]
    assert local_mat.loc["Sp A", "Sp A"] == 100.0
    assert global_mat.loc["Sp A", "Sp B"] == global_mat.loc["Sp B", "Sp A"]


def test_msa_conservation_and_phylogeny_symmetry_and_jc69(monkeypatch, tmp_path):
    monkeypatch.setattr(msa_mod, "TABLES_DIR", tmp_path / "tables")
    monkeypatch.setattr(phylo_mod, "TABLES_DIR", tmp_path / "tables")
    monkeypatch.setattr(phylo_mod, "PHYLOGENY_DIR", tmp_path / "phylo")
    (tmp_path / "tables").mkdir()
    (tmp_path / "phylo").mkdir()

    records = [
        SeqRecord(Seq("ATGCGTACGT--ATGC"), id="E_coli"),
        SeqRecord(Seq("ATGCGTACGT--ATGG"), id="S_enterica"),
        SeqRecord(Seq("ATGCGGACGT--TTCC"), id="P_aeruginosa"),
        SeqRecord(Seq("TTGCGGACCTAATTCC"), id="B_subtilis"),
    ]
    alignment = MultipleSeqAlignment(records)
    summary, profile_df = compute_msa_conservation(alignment, window_size=4, step_size=2)

    assert summary["num_sequences"] == 4
    assert summary["alignment_length_bp"] == 16
    assert summary["gap_containing_columns"] == 2
    assert not profile_df.empty

    id_df, pdist_df, jc69_df = compute_msa_pairwise_matrices(alignment)
    assert id_df.loc["E_coli", "S_enterica"] > id_df.loc["E_coli", "B_subtilis"]
    assert pdist_df.loc["E_coli", "E_coli"] == 0.0
    # Verify exact Jukes-Cantor formula on E_coli vs S_enterica (14 comparable bases, 1 mismatch -> p=1/14)
    expected_p = 1.0 / 14.0
    expected_jc = round(-0.75 * math.log(1.0 - (4.0 / 3.0) * expected_p), 5)
    assert jc69_df.loc["E_coli", "S_enterica"] == pytest.approx(expected_jc, abs=1e-5)

    phylo = build_phylogenetic_trees(alignment, jc69_df=jc69_df)
    assert "E_coli" in phylo["nj_newick"]
    assert "B_subtilis" in phylo["upgma_newick"]


def test_generated_project_outputs_exist_and_are_valid():
    """Verify full NCBI-backed pipeline artifacts exist with expected schema and biological properties."""
    metadata_csv = PROCESSED_DIR / "species_metadata.csv"
    if not metadata_csv.exists():
        pytest.skip("Run `python run_pipeline.py` first to generate live NCBI outputs.")

    meta_df = pd.read_csv(metadata_csv)
    assert len(meta_df) == 5
    assert set(meta_df["species"]) == {t.species for t in TARGET_SPECIES}
    assert (meta_df["length_bp"] >= 1400).all()

    for t in TARGET_SPECIES:
        assert (RAW_FASTA_DIR / f"{t.key}_{t.accession}.fasta").exists()

    comp_df = pd.read_csv(TABLES_DIR / "nucleotide_composition.csv")
    assert len(comp_df) == 5
    assert ((comp_df["gc_content_pct"] > 45) & (comp_df["gc_content_pct"] < 65)).all()

    msa_id_df = pd.read_csv(TABLES_DIR / "msa_pairwise_identity.csv", index_col=0)
    # Enterobacteriaceae pair (E. coli & S. enterica) must share higher 16S identity than E. coli & B. subtilis
    assert msa_id_df.loc["E_coli", "S_enterica"] > msa_id_df.loc["E_coli", "B_subtilis"]
    assert msa_id_df.loc["E_coli", "S_enterica"] > msa_id_df.loc["E_coli", "S_aureus"]

    assert (ALIGNMENT_DIR / "aligned_16s_rrna.fasta").exists()
    assert (ALIGNMENT_DIR / "aligned_16s_rrna.aln").exists()
    assert (PHYLOGENY_DIR / "16s_nj_tree.nwk").exists()
    assert (PHYLOGENY_DIR / "16s_upgma_tree.nwk").exists()

    expected_figs = [
        "fig1_nucleotide_composition_and_gc.png",
        "fig2_sequence_similarity_heatmaps.png",
        "fig3_phylogenetic_trees.png",
        "fig4_conserved_vs_variable_regions.png",
        "fig5_local_vs_global_identity.png",
    ]
    for fig_name in expected_figs:
        fig_path = FIGURES_DIR / fig_name
        assert fig_path.exists() and fig_path.stat().st_size > 10_000
