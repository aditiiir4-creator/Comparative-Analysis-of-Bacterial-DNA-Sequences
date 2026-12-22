"""Nucleotide composition and GC content analysis using Biopython."""

from __future__ import annotations

import json
from typing import Any

import pandas as pd
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction

from src.config import TABLES_DIR, SpeciesTarget, ensure_project_dirs


def compute_sequence_composition(target: SpeciesTarget, record: SeqRecord) -> dict[str, Any]:
    """Compute base counts, percentages, and GC content for a single DNA sequence."""
    seq = record.seq.upper()
    seq_str = str(seq)
    total_len = len(seq_str)

    count_a = seq_str.count("A")
    count_t = seq_str.count("T")
    count_g = seq_str.count("G")
    count_c = seq_str.count("C")
    canonical_sum = count_a + count_t + count_g + count_c
    count_ambiguous = total_len - canonical_sum

    # Biopython's gc_fraction(seq) handles standard and IUPAC bases accurately;
    # we also compute exact canonical GC% = (G + C) / (A + T + G + C) * 100.
    gc_biopython_pct = float(gc_fraction(seq) * 100.0)
    gc_canonical_pct = ((count_g + count_c) / canonical_sum * 100.0) if canonical_sum else 0.0
    at_pct = ((count_a + count_t) / canonical_sum * 100.0) if canonical_sum else 0.0

    purine_count = count_a + count_g
    pyrimidine_count = count_t + count_c

    return {
        "key": target.key,
        "short_name": target.short_name,
        "species": target.species,
        "accession": target.accession,
        "gram_stain": target.gram_stain,
        "phylum": target.phylum,
        "family": target.family,
        "length_bp": total_len,
        "canonical_bp": canonical_sum,
        "ambiguous_bp": count_ambiguous,
        "count_A": count_a,
        "count_T": count_t,
        "count_G": count_g,
        "count_C": count_c,
        "pct_A": round(count_a / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pct_T": round(count_t / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pct_G": round(count_g / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pct_C": round(count_c / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "gc_content_pct": round(gc_biopython_pct, 2),
        "gc_canonical_pct": round(gc_canonical_pct, 2),
        "at_content_pct": round(at_pct, 2),
        "purine_pct": round(purine_count / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "pyrimidine_pct": round(pyrimidine_count / canonical_sum * 100.0, 2) if canonical_sum else 0.0,
        "at_gc_ratio": round((count_a + count_t) / (count_g + count_c), 3) if (count_g + count_c) else 0.0,
        "purine_pyrimidine_ratio": round(purine_count / pyrimidine_count, 3) if pyrimidine_count else 0.0,
    }


def analyze_all_compositions(records: list[tuple[SpeciesTarget, SeqRecord]]) -> pd.DataFrame:
    """Compute nucleotide composition table across all species and export CSV/JSON."""
    ensure_project_dirs()
    rows = [compute_sequence_composition(target, record) for target, record in records]
    df = pd.DataFrame(rows)

    csv_path = TABLES_DIR / "nucleotide_composition.csv"
    json_path = TABLES_DIR / "nucleotide_composition.json"
    df.to_csv(csv_path, index=False)
    json_path.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    return df
