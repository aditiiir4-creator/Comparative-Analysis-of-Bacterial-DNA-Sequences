"""Central configuration for the 16S rRNA comparative bioinformatics project."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data"
RAW_FASTA_DIR = DATA_DIR / "raw" / "fasta"
RAW_GENBANK_DIR = DATA_DIR / "raw" / "genbank"
PROCESSED_DIR = DATA_DIR / "processed"

RESULTS_DIR = BASE_DIR / "results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
BLAST_DIR = RESULTS_DIR / "blast"
ALIGNMENT_DIR = RESULTS_DIR / "alignment"
PHYLOGENY_DIR = RESULTS_DIR / "phylogeny"

NOTEBOOKS_DIR = BASE_DIR / "notebooks"

NCBI_EMAIL = "bioinformatics.student@example.org"
NCBI_TOOL = "bacterial_16s_comparative_analysis"
NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EBI_CLUSTALO_BASE = "https://www.ebi.ac.uk/Tools/services/rest/clustalo"


@dataclass(frozen=True)
class SpeciesTarget:
    """Metadata and curated NCBI RefSeq accession for a target bacterial species."""

    key: str
    species: str
    short_name: str
    accession: str
    strain: str
    gram_stain: str
    phylum: str
    tax_class: str
    family: str
    morphology: str
    color: str


TARGET_SPECIES: tuple[SpeciesTarget, ...] = (
    SpeciesTarget(
        key="escherichia_coli",
        species="Escherichia coli",
        short_name="E. coli",
        accession="NR_102804.1",
        strain="K-12 substr. MG1655",
        gram_stain="Gram-negative",
        phylum="Pseudomonadota",
        tax_class="Gammaproteobacteria",
        family="Enterobacteriaceae",
        morphology="Rod (bacillus)",
        color="#1f77b4",
    ),
    SpeciesTarget(
        key="salmonella_enterica",
        species="Salmonella enterica",
        short_name="S. enterica",
        accession="NR_119108.1",
        strain="subsp. enterica serovar Typhimurium ATCC 13311",
        gram_stain="Gram-negative",
        phylum="Pseudomonadota",
        tax_class="Gammaproteobacteria",
        family="Enterobacteriaceae",
        morphology="Rod (bacillus)",
        color="#17becf",
    ),
    SpeciesTarget(
        key="pseudomonas_aeruginosa",
        species="Pseudomonas aeruginosa",
        short_name="P. aeruginosa",
        accession="NR_117678.1",
        strain="DSM 50071",
        gram_stain="Gram-negative",
        phylum="Pseudomonadota",
        tax_class="Gammaproteobacteria",
        family="Pseudomonadaceae",
        morphology="Rod (bacillus)",
        color="#2ca02c",
    ),
    SpeciesTarget(
        key="bacillus_subtilis",
        species="Bacillus subtilis",
        short_name="B. subtilis",
        accession="NR_112116.2",
        strain="IAM 12118",
        gram_stain="Gram-positive",
        phylum="Bacillota",
        tax_class="Bacilli",
        family="Bacillaceae",
        morphology="Rod (bacillus), endospore-forming",
        color="#d62728",
    ),
    SpeciesTarget(
        key="staphylococcus_aureus",
        species="Staphylococcus aureus",
        short_name="S. aureus",
        accession="NR_118997.2",
        strain="ATCC 12600",
        gram_stain="Gram-positive",
        phylum="Bacillota",
        tax_class="Bacilli",
        family="Staphylococcaceae",
        morphology="Coccus (grape-like clusters)",
        color="#ff7f0e",
    ),
)


def ensure_project_dirs() -> None:
    """Create all expected output and data directories if they do not exist."""
    for directory in (
        RAW_FASTA_DIR,
        RAW_GENBANK_DIR,
        PROCESSED_DIR,
        TABLES_DIR,
        FIGURES_DIR,
        BLAST_DIR,
        ALIGNMENT_DIR,
        PHYLOGENY_DIR,
        NOTEBOOKS_DIR,
    ):
        directory.mkdir(parents=True, exist_ok=True)
