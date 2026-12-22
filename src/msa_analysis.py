"""Multiple Sequence Alignment (progressive UPGMA profile aligner + Clustal reader) and conservation profiling."""

from __future__ import annotations

import json
import math
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
from Bio import AlignIO, SeqIO
from Bio.Align import MultipleSeqAlignment, PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.config import ALIGNMENT_DIR, PROCESSED_DIR, TABLES_DIR, ensure_project_dirs

# Approximate E. coli 16S rRNA hypervariable region coordinates (1-based bp)
HYPERVARIABLE_REGIONS: tuple[tuple[str, int, int], ...] = (
    ("V1", 69, 99),
    ("V2", 137, 242),
    ("V3", 433, 497),
    ("V4", 576, 682),
    ("V5", 822, 879),
    ("V6", 986, 1043),
    ("V7", 1117, 1173),
    ("V8", 1243, 1294),
    ("V9", 1435, 1465),
)


def _profile_consensus(aligned_seqs: list[str]) -> str:
    """Compute column-wise consensus nucleotide string for a pre-aligned profile."""
    if not aligned_seqs:
        return ""
    aln_len = len(aligned_seqs[0])
    chars: list[str] = []
    for col in range(aln_len):
        bases = [seq[col] for seq in aligned_seqs if seq[col] != "-"]
        if not bases:
            chars.append("N")
        else:
            chars.append(Counter(bases).most_common(1)[0][0])
    return "".join(chars)


def _merge_profiles(
    profile_a: list[tuple[str, str, str]],
    profile_b: list[tuple[str, str, str]],
    aligner: PairwiseAligner,
) -> list[tuple[str, str, str]]:
    """Align two pre-aligned sequence profiles using their consensus strings and project gaps."""
    cons_a = _profile_consensus([seq for _, _, seq in profile_a])
    cons_b = _profile_consensus([seq for _, _, seq in profile_b])
    aln = aligner.align(cons_a, cons_b)[0]
    gapped_a = str(aln[0])
    gapped_b = str(aln[1])

    new_seqs_a = [[] for _ in profile_a]
    new_seqs_b = [[] for _ in profile_b]

    idx_a = 0
    idx_b = 0
    for ch_a, ch_b in zip(gapped_a, gapped_b):
        if ch_a == "-":
            for s_list in new_seqs_a:
                s_list.append("-")
        else:
            for k, (_, _, seq) in enumerate(profile_a):
                new_seqs_a[k].append(seq[idx_a])
            idx_a += 1

        if ch_b == "-":
            for s_list in new_seqs_b:
                s_list.append("-")
        else:
            for k, (_, _, seq) in enumerate(profile_b):
                new_seqs_b[k].append(seq[idx_b])
            idx_b += 1

    merged: list[tuple[str, str, str]] = []
    for (rec_id, desc, _), chars in zip(profile_a, new_seqs_a):
        merged.append((rec_id, desc, "".join(chars)))
    for (rec_id, desc, _), chars in zip(profile_b, new_seqs_b):
        merged.append((rec_id, desc, "".join(chars)))
    return merged


def _strip_all_gap_columns(profile: list[tuple[str, str, str]]) -> list[tuple[str, str, str]]:
    """Drop alignment columns where every sequence contains a gap '-'."""
    if not profile:
        return profile
    aln_len = len(profile[0][2])
    keep_cols = [col for col in range(aln_len) if any(seq[col] != "-" for _, _, seq in profile)]
    return [
        (rec_id, desc, "".join(seq[col] for col in keep_cols))
        for rec_id, desc, seq in profile
    ]


def _alignment_sum_of_pairs_matches(profile: list[tuple[str, str, str]]) -> int:
    """Count exact pairwise base matches across all columns for refinement checks."""
    aln_len = len(profile[0][2])
    total = 0
    seqs = [seq for _, _, seq in profile]
    for col in range(aln_len):
        counts = Counter(s[col] for s in seqs if s[col] != "-")
        for cnt in counts.values():
            total += cnt * (cnt - 1) // 2
    return total


def progressive_upgma_msa(records: list[SeqRecord]) -> MultipleSeqAlignment:
    """Perform UPGMA-guided progressive multiple sequence alignment using Biopython PairwiseAligner."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0

    n = len(records)
    # Build pairwise distance matrix (1 - global identity) for UPGMA guide tree
    dist: dict[tuple[int, int], float] = {}
    for i in range(n):
        seq_i = str(records[i].seq).upper()
        for j in range(i + 1, n):
            seq_j = str(records[j].seq).upper()
            aln = aligner.align(seq_i, seq_j)[0]
            counts = aln.counts()
            identity = counts.identities / max(1, len(aln[0]))
            d = 1.0 - identity
            dist[(i, j)] = dist[(j, i)] = d

    clusters: dict[int, list[tuple[str, str, str]]] = {
        i: [(rec.id, rec.description, str(rec.seq).upper())] for i, rec in enumerate(records)
    }
    sizes: dict[int, int] = {i: 1 for i in range(n)}
    next_id = n

    while len(clusters) > 1:
        keys = sorted(clusters.keys())
        best_pair = (keys[0], keys[1])
        best_d = float("inf")
        for idx_a in range(len(keys)):
            for idx_b in range(idx_a + 1, len(keys)):
                ka, kb = keys[idx_a], keys[idx_b]
                if dist[(ka, kb)] < best_d:
                    best_d = dist[(ka, kb)]
                    best_pair = (ka, kb)

        ka, kb = best_pair
        merged_profile = _merge_profiles(clusters[ka], clusters[kb], aligner)
        merged_id = next_id
        next_id += 1

        size_a, size_b = sizes[ka], sizes[kb]
        del clusters[ka]
        del clusters[kb]

        for kc in clusters:
            d_new = (dist[(ka, kc)] * size_a + dist[(kb, kc)] * size_b) / (size_a + size_b)
            dist[(merged_id, kc)] = dist[(kc, merged_id)] = d_new

        clusters[merged_id] = merged_profile
        sizes[merged_id] = size_a + size_b

    profile = next(iter(clusters.values()))

    # One round of leave-one-out iterative refinement to polish indel boundaries
    order_map = {rec.id: idx for idx, rec in enumerate(records)}
    best_score = _alignment_sum_of_pairs_matches(profile)
    for target_id in [rec.id for rec in records]:
        others = [item for item in profile if item[0] != target_id]
        target_item = next(item for item in profile if item[0] == target_id)
        ungapped_target = (target_item[0], target_item[1], target_item[2].replace("-", ""))
        others_clean = _strip_all_gap_columns(others)
        candidate = _strip_all_gap_columns(_merge_profiles(others_clean, [ungapped_target], aligner))
        cand_score = _alignment_sum_of_pairs_matches(candidate)
        if cand_score > best_score:
            profile = candidate
            best_score = cand_score

    profile.sort(key=lambda item: order_map[item[0]])
    return MultipleSeqAlignment(
        [SeqRecord(Seq(seq), id=rec_id, description=desc) for rec_id, desc, seq in profile]
    )


def _write_clustal_format(alignment: MultipleSeqAlignment, out_path: Path) -> None:
    """Write a readable Clustal-style interleaved alignment file with consensus markers."""
    n = len(alignment)
    aln_len = alignment.get_alignment_length()
    ids = [rec.id for rec in alignment]
    seqs = [str(rec.seq).upper() for rec in alignment]
    pad = max(len(i) for i in ids) + 4

    lines = ["CLUSTAL format multiple sequence alignment (progressive UPGMA profile aligner)", ""]
    block = 60
    for start in range(0, aln_len, block):
        end = min(aln_len, start + block)
        for rec_id, seq in zip(ids, seqs):
            lines.append(f"{rec_id:<{pad}}{seq[start:end]}")
        stars = []
        for col in range(start, end):
            col_bases = [s[col] for s in seqs]
            stars.append("*" if "-" not in col_bases and len(set(col_bases)) == 1 else " ")
        lines.append(f"{'':<{pad}}{''.join(stars)}")
        lines.append("")

    out_path.write_text("\n".join(lines), encoding="utf-8")


def run_multiple_sequence_alignment(
    input_fasta: Path | None = None,
    force_run: bool = False,
) -> tuple[MultipleSeqAlignment, str]:
    """Run (or load cached) Multiple Sequence Alignment for the 16S rRNA sequences.

    Checks for a local `clustalo` / `muscle` executable first; if not installed locally,
    runs the built-in UPGMA-guided progressive aligner via Biopython PairwiseAligner.
    """
    ensure_project_dirs()
    if input_fasta is None:
        input_fasta = PROCESSED_DIR / "all_16s_rrna.fasta"

    aligned_fasta_path = ALIGNMENT_DIR / "aligned_16s_rrna.fasta"
    aligned_clustal_path = ALIGNMENT_DIR / "aligned_16s_rrna.aln"

    if not force_run and aligned_fasta_path.exists():
        alignment = AlignIO.read(str(aligned_fasta_path), "fasta")
        return alignment, "Cached Multiple Sequence Alignment"

    clustalo_bin = shutil.which("clustalo")
    if clustalo_bin:
        subprocess.run(
            [clustalo_bin, "-i", str(input_fasta), "-o", str(aligned_fasta_path), "--force"],
            check=True,
        )
        alignment = AlignIO.read(str(aligned_fasta_path), "fasta")
        _write_clustal_format(alignment, aligned_clustal_path)
        return alignment, "Local Clustal Omega CLI"

    records = list(SeqIO.parse(str(input_fasta), "fasta"))
    alignment = progressive_upgma_msa(records)
    AlignIO.write(alignment, str(aligned_fasta_path), "fasta")
    _write_clustal_format(alignment, aligned_clustal_path)
    return alignment, "UPGMA-Guided Progressive Aligner (Biopython PairwiseAligner)"


def annotate_hypervariable_region(position_1based: int) -> str:
    """Map an alignment position (approximate 16S coordinates) to V1-V9 or Conserved."""
    for name, start, end in HYPERVARIABLE_REGIONS:
        if start <= position_1based <= end:
            return name
    return "Conserved/Flanking"


def compute_msa_conservation(
    alignment: MultipleSeqAlignment,
    window_size: int = 50,
    step_size: int = 10,
) -> tuple[dict[str, Any], pd.DataFrame]:
    """Compute column-wise conservation statistics and sliding-window entropy profile."""
    ensure_project_dirs()
    n_seqs = len(alignment)
    aln_len = alignment.get_alignment_length()

    conserved_cols = 0
    variable_ungapped_cols = 0
    gap_cols = 0
    col_identities: list[float] = []
    col_entropies: list[float] = []

    for col_idx in range(aln_len):
        column = [str(rec.seq[col_idx]).upper() for rec in alignment]
        non_gap = [base for base in column if base != "-"]
        has_gap = len(non_gap) < n_seqs
        if has_gap:
            gap_cols += 1

        counts = Counter(non_gap)
        if not counts:
            col_identities.append(0.0)
            col_entropies.append(0.0)
            continue

        top_freq = counts.most_common(1)[0][1]
        col_identities.append(top_freq / n_seqs * 100.0)

        if not has_gap and len(counts) == 1:
            conserved_cols += 1
        elif not has_gap and len(counts) > 1:
            variable_ungapped_cols += 1

        total_non_gap = len(non_gap)
        entropy = 0.0
        for count in counts.values():
            p = count / total_non_gap
            if p > 0:
                entropy -= p * math.log2(p)
        col_entropies.append(entropy)

    profile_rows: list[dict[str, Any]] = []
    for start in range(0, max(1, aln_len - window_size + 1), step_size):
        end = min(aln_len, start + window_size)
        midpoint = (start + end) // 2 + 1
        window_id = sum(col_identities[start:end]) / (end - start)
        window_ent = sum(col_entropies[start:end]) / (end - start)
        profile_rows.append(
            {
                "window_start": start + 1,
                "window_end": end,
                "midpoint_bp": midpoint,
                "mean_conservation_pct": round(window_id, 2),
                "mean_shannon_entropy": round(window_ent, 4),
                "region_annotation": annotate_hypervariable_region(midpoint),
            }
        )

    profile_df = pd.DataFrame(profile_rows)
    profile_csv = TABLES_DIR / "msa_conservation_profile.csv"
    profile_df.to_csv(profile_csv, index=False)

    summary = {
        "num_sequences": n_seqs,
        "alignment_length_bp": aln_len,
        "strictly_conserved_columns": conserved_cols,
        "strictly_conserved_pct": round(conserved_cols / aln_len * 100.0, 2) if aln_len else 0.0,
        "variable_ungapped_columns": variable_ungapped_cols,
        "variable_ungapped_pct": round(variable_ungapped_cols / aln_len * 100.0, 2) if aln_len else 0.0,
        "gap_containing_columns": gap_cols,
        "gap_containing_pct": round(gap_cols / aln_len * 100.0, 2) if aln_len else 0.0,
        "mean_column_conservation_pct": round(sum(col_identities) / aln_len, 2) if aln_len else 0.0,
        "mean_shannon_entropy_bits": round(sum(col_entropies) / aln_len, 4) if aln_len else 0.0,
    }
    (TABLES_DIR / "msa_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary, profile_df
