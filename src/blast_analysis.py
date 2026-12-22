"""Pairwise BLAST-style alignment analysis and live NCBI BLASTn integration."""

from __future__ import annotations

import re
import time
from typing import Any

import pandas as pd
import requests
from Bio.Align import PairwiseAligner
from Bio.Blast import NCBIXML
from Bio.SeqRecord import SeqRecord

from src.config import BLAST_DIR, NCBI_EMAIL, NCBI_TOOL, TABLES_DIR, SpeciesTarget, ensure_project_dirs

NCBI_BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"


def _create_blastn_local_aligner() -> PairwiseAligner:
    """Create a local aligner matching NCBI BLASTn reward/penalty ratios."""
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -2.0
    return aligner


def _create_global_aligner() -> PairwiseAligner:
    """Create a Needleman-Wunsch global aligner for full-length comparison."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0
    return aligner


def compute_pairwise_blast_comparisons(
    records: list[tuple[SpeciesTarget, SeqRecord]],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compare all species pairs using both local (BLAST-like) and global alignment.

    Returns:
      - pairwise_df: Long-form comparison table for all unique pairs (10 pairs)
      - local_matrix_df: Symmetric 5x5 local alignment identity matrix (%)
      - global_matrix_df: Symmetric 5x5 global alignment identity matrix (%)
    """
    ensure_project_dirs()
    local_aligner = _create_blastn_local_aligner()
    global_aligner = _create_global_aligner()

    n = len(records)
    labels = [t.short_name for t, _ in records]
    local_mat = [[100.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    global_mat = [[100.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    pair_rows: list[dict[str, Any]] = []
    excerpt_blocks: list[str] = []

    for i in range(n):
        target_a, rec_a = records[i]
        seq_a = str(rec_a.seq).upper()
        for j in range(i + 1, n):
            target_b, rec_b = records[j]
            seq_b = str(rec_b.seq).upper()

            local_aln = local_aligner.align(seq_a, seq_b)[0]
            local_counts = local_aln.counts()
            local_aln_len = len(local_aln[0])
            local_identical = int(local_counts.identities)
            local_mismatches = int(local_counts.mismatches)
            local_gaps = int(local_counts.internal_gaps + local_counts.left_gaps + local_counts.right_gaps)
            local_id_pct = (local_identical / local_aln_len * 100.0) if local_aln_len else 0.0

            a_blocks, b_blocks = local_aln.aligned
            span_a = int(a_blocks[-1][1] - a_blocks[0][0]) if len(a_blocks) else 0
            span_b = int(b_blocks[-1][1] - b_blocks[0][0]) if len(b_blocks) else 0
            cov_a_pct = span_a / len(seq_a) * 100.0 if seq_a else 0.0
            cov_b_pct = span_b / len(seq_b) * 100.0 if seq_b else 0.0

            global_aln = global_aligner.align(seq_a, seq_b)[0]
            global_counts = global_aln.counts()
            global_aln_len = len(global_aln[0])
            global_identical = int(global_counts.identities)
            global_mismatches = int(global_counts.mismatches)
            global_comparable = global_identical + global_mismatches
            global_full_id_pct = (global_identical / global_aln_len * 100.0) if global_aln_len else 0.0
            global_ungapped_id_pct = (global_identical / global_comparable * 100.0) if global_comparable else 0.0

            local_mat[i][j] = local_mat[j][i] = round(local_id_pct, 2)
            global_mat[i][j] = global_mat[j][i] = round(global_full_id_pct, 2)

            pair_rows.append(
                {
                    "species_a": target_a.species,
                    "short_a": target_a.short_name,
                    "accession_a": target_a.accession,
                    "species_b": target_b.species,
                    "short_b": target_b.short_name,
                    "accession_b": target_b.accession,
                    "same_family": target_a.family == target_b.family,
                    "same_gram_stain": target_a.gram_stain == target_b.gram_stain,
                    "local_score": round(float(local_aln.score), 1),
                    "local_align_len_bp": local_aln_len,
                    "local_identities": local_identical,
                    "local_mismatches": local_mismatches,
                    "local_gaps": local_gaps,
                    "local_identity_pct": round(local_id_pct, 2),
                    "query_coverage_a_pct": round(cov_a_pct, 2),
                    "query_coverage_b_pct": round(cov_b_pct, 2),
                    "global_align_len_bp": global_aln_len,
                    "global_identities": global_identical,
                    "global_full_identity_pct": round(global_full_id_pct, 2),
                    "global_ungapped_identity_pct": round(global_ungapped_id_pct, 2),
                }
            )

            excerpt_blocks.append(
                f"=== {target_a.species} ({target_a.accession}) vs {target_b.species} ({target_b.accession}) ===\n"
                f"Local BLAST-style Score: {local_aln.score:.1f} | Identity: {local_identical}/{local_aln_len} ({local_id_pct:.2f}%) | "
                f"Gaps: {local_gaps} | Coverage: {cov_a_pct:.1f}% / {cov_b_pct:.1f}%\n"
                f"Global Identity (with gaps): {global_full_id_pct:.2f}% | Global Identity (ungapped comparable): {global_ungapped_id_pct:.2f}%\n"
                + "\n".join(str(local_aln).splitlines()[:12])
                + "\n"
            )

    pairwise_df = pd.DataFrame(pair_rows).sort_values("local_identity_pct", ascending=False).reset_index(drop=True)
    local_matrix_df = pd.DataFrame(local_mat, index=labels, columns=labels)
    global_matrix_df = pd.DataFrame(global_mat, index=labels, columns=labels)

    pairwise_df.to_csv(BLAST_DIR / "pairwise_blast_comparison.csv", index=False)
    pairwise_df.to_csv(TABLES_DIR / "pairwise_blast_comparison.csv", index=False)
    local_matrix_df.to_csv(TABLES_DIR / "pairwise_local_identity_matrix.csv")
    global_matrix_df.to_csv(TABLES_DIR / "pairwise_global_identity_matrix.csv")
    (BLAST_DIR / "blast_alignment_excerpts.txt").write_text("\n".join(excerpt_blocks), encoding="utf-8")

    return pairwise_df, local_matrix_df, global_matrix_df


def _submit_ncbi_blast_batch(
    multi_fasta: str,
    database: str = "16S_ribosomal_RNA",
    hitlist_size: int = 5,
    timeout_seconds: int = 180,
) -> str:
    """Submit a multi-FASTA batch query to NCBI BLAST CGI and poll until XML is ready."""
    put_resp = requests.post(
        NCBI_BLAST_URL,
        data={
            "CMD": "Put",
            "PROGRAM": "blastn",
            "DATABASE": database,
            "QUERY": multi_fasta,
            "HITLIST_SIZE": str(hitlist_size),
            "EXPECT": "1e-10",
            "MEGABLAST": "yes",
            "TOOL": NCBI_TOOL,
            "EMAIL": NCBI_EMAIL,
        },
        timeout=30,
    )
    put_resp.raise_for_status()

    rid_match = re.search(r"RID\s*=\s*([A-Z0-9]+)", put_resp.text)
    if not rid_match:
        raise RuntimeError("NCBI BLAST submission did not return a Request ID (RID).")
    rid = rid_match.group(1)

    rtoe_match = re.search(r"RTOE\s*=\s*(\d+)", put_resp.text)
    rtoe = int(rtoe_match.group(1)) if rtoe_match else 10
    time.sleep(max(10, min(rtoe, 20)))

    deadline = time.time() + timeout_seconds
    while time.time() < deadline:
        status_resp = requests.get(
            NCBI_BLAST_URL,
            params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid},
            timeout=30,
        )
        status_resp.raise_for_status()
        status_text = status_resp.text
        if "Status=READY" in status_text:
            break
        if "Status=FAILED" in status_text or "Status=UNKNOWN" in status_text:
            raise RuntimeError(f"NCBI BLAST job {rid} failed: {status_text[:300]}")
        time.sleep(10)
    else:
        raise TimeoutError(f"NCBI BLAST job {rid} timed out after {timeout_seconds}s")

    xml_resp = requests.get(
        NCBI_BLAST_URL,
        params={
            "CMD": "Get",
            "FORMAT_TYPE": "XML",
            "RID": rid,
            "HITLIST_SIZE": str(hitlist_size),
        },
        timeout=60,
    )
    xml_resp.raise_for_status()
    if "<BlastOutput>" not in xml_resp.text:
        raise RuntimeError(f"Unexpected BLAST XML payload for RID {rid}")
    return xml_resp.text


def run_ncbi_remote_blastn(
    records: list[tuple[SpeciesTarget, SeqRecord]],
    database: str = "16S_ribosomal_RNA",
    hitlist_size: int = 5,
    force_run: bool = False,
) -> pd.DataFrame:
    """Query NCBI BLASTn against the 16S ribosomal RNA database (or parse cached batch XML)."""
    ensure_project_dirs()
    batch_xml_path = BLAST_DIR / "ncbi_blastn_batch.xml"

    if force_run or not batch_xml_path.exists():
        multi_fasta = "\n".join(
            f">{target.short_name.replace('. ', '_')}|{target.accession} {target.species}\n{str(rec.seq).upper()}"
            for target, rec in records
        )
        xml_text = _submit_ncbi_blast_batch(
            multi_fasta=multi_fasta,
            database=database,
            hitlist_size=hitlist_size,
        )
        batch_xml_path.write_text(xml_text, encoding="utf-8")

    all_hits: list[dict[str, Any]] = []
    with batch_xml_path.open("r", encoding="utf-8") as xml_handle:
        blast_records = list(NCBIXML.parse(xml_handle))

    for (target, record), blast_rec in zip(records, blast_records):
        q_len = blast_rec.query_length or len(record.seq)
        for rank, alignment in enumerate(blast_rec.alignments[:hitlist_size], start=1):
            if not alignment.hsps:
                continue
            hsp = alignment.hsps[0]
            pct_id = (hsp.identities / hsp.align_length * 100.0) if hsp.align_length else 0.0
            q_cov = ((hsp.query_end - hsp.query_start + 1) / q_len * 100.0) if q_len else 0.0
            all_hits.append(
                {
                    "query_species": target.species,
                    "query_short_name": target.short_name,
                    "query_accession": target.accession,
                    "hit_rank": rank,
                    "hit_accession": alignment.accession,
                    "hit_title": alignment.hit_def,
                    "identity_pct": round(pct_id, 2),
                    "align_length": int(hsp.align_length),
                    "identities": int(hsp.identities),
                    "gaps": int(hsp.gaps),
                    "query_coverage_pct": round(q_cov, 2),
                    "e_value": float(hsp.expect),
                    "bit_score": round(float(hsp.bits), 1),
                }
            )

    hits_df = pd.DataFrame(all_hits)
    hits_df.to_csv(BLAST_DIR / "ncbi_blastn_top_hits.csv", index=False)
    hits_df.to_csv(TABLES_DIR / "ncbi_blastn_top_hits.csv", index=False)
    return hits_df
