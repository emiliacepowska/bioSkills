"""
Build a curated protein complex table for the proteins detected in my IP-MS data.

Adapted from the MARCS complexes code by Saulius Lukauskas:
https://github.com/lukauskas/publications-lukauskas-2024-marcs/tree/master/00-main-results/src/snapanalysis/external/complexes
(ebi.py, epifactors.py, curated.py; licensed CC BY-NC-SA 4.0, so this file is too).

Steps (same as curated.py):
1. Complexes are defined only by subunits detected in my data.
2. Only complexes with >= 2 detected subunits are kept.
3. Complexes with exactly the same detected subunits are merged automatically.
4. Variants of the same complex are merged with manual rules (FORCED_MERGES).
5. Merged complexes get short names (RENAMING_MAP).
6. Manually curated complexes are added (lukauskas_manual_complexes.csv + my_manual_complexes.csv).

Changes compared to the original:
- current download links (Complex Portal moved to complextab/9606.tsv)
- proteins are mapped by UniProt accession from my data table (PG.ProteinGroups + Gene)
  instead of the MARCS MaxQuant/HGNC tables
- CSV output instead of HDF5/Excel, print() instead of logger/tqdm
- no networkx: identical complex columns are grouped with pandas

Usage:
    python build_complex_table.py --data-table preprocessing/data_tables/HCT_Rat_2025_150mM_data_table.csv \
                                  --output-dir results/complexes \
                                  --download-dir annotation/complexes_downloads
"""

import argparse
import os
import urllib.request
from datetime import date

import pandas as pd


# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

COMPLEX_PORTAL_URL = "https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv"
EPIFACTORS_COMPLEXES_URL = "https://epifactors.autosome.org/public_data/current/EpiGenes_complexes.csv"
EPIFACTORS_GENES_URL = "https://epifactors.autosome.org/public_data/current/EpiGenes_main.csv"

# columns in my data table
PROTEIN_GROUP_COLUMN = "PG.ProteinGroups"   # e.g. "A0A8I5KQE6;P08865"
GENE_COLUMN = "Gene"                         # e.g. "RPSA2"

MIN_IDENTIFIABLE_SUBUNITS = 2

EPIFACTORS_SOURCE = "epifactors:10.1093/database/bav067"
EBI_SOURCE = "ebi_complex:10.1093/nar/gku975"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
LUKAUSKAS_MANUAL_FILE = os.path.join(SCRIPT_DIR, "lukauskas_manual_complexes.csv")
MY_MANUAL_FILE = os.path.join(SCRIPT_DIR, "my_manual_complexes.csv")


# ---------------------------------------------------------------------------
# Curation rules from Lukauskas (copied unchanged from curated.py)
# ---------------------------------------------------------------------------

FORCED_MERGES = {('B-WICH chromatin remodelling complex', 'B-WICH'),
                 ('BRCC ubiquitin ligase complex', 'BRCC'),
                 ('Ino80', 'INO80 chromatin remodeling complex'),
                 ('NSL histone acetyltransferase complex', 'NSL'),
                 ('NuA4 histone acetyltransferase complex', 'NuA4'),
                 ('NuRF chromatin remodelling complex', 'NuRF'),
                 ('SRCAP histone exchanging complex', 'SRCAP'),
                 # I am not sure about the quality of TFTC-HAT annotation
                 ('TFTC histone acetylation complex', 'TFTC-HAT'),
                 ('SAGA complex', 'SAGA', 'STAGA'),
                 ('HBO1',
                  'HBO1-4.1 histone acetyltransferase complex',
                  'HBO1-4.2 histone acetyltransferase complex',
                  'HBO1-4.3 histone acetyltransferase complex',
                  'HBO1-5.1 histone acetyltransferase complex',
                  'HBO1-5.2 histone acetyltransferase complex',
                  'HBO1-5.3 histone acetyltransferase complex'),
                 ('Exon junction core complex, MAGOH variant',
                  'Exon junction core complex, MAGOHB variant',
                  'Exon junction subcomplex MAGOHB-Y14'),
                 ('MOZ/MORF',
                  'MOZ1 histone acetyltransferase complex',
                  'MOZ2 histone acetyltransferase complex',
                  'MOZ3 histone acetyltransferase complex',
                  'MORF1 histone acetyltransferase complex',
                  'MORF2 histone acetyltransferase complex',
                  'MORF3 histone acetyltransferase complex'),
                 ('ATAC', 'GCN5-containing ATAC complex', 'PCAF-containing ATAC complex'),
                 (
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1A-SMARCA2 variant',
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1A-SMARCA4 variant',
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1B-SMARCA2 variant',
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1B-SMARCA4 variant',
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1A-SMARCA2 variant',
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1A-SMARCA4 variant',
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1B-SMARCA2 variant',
                     'SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1B-SMARCA4 variant',
                     'BAF'),
                 (
                     'Polybromo-associated SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A variant',
                     'Polybromo-associated SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B variant',
                     'PBAF'),
                 ('MBD2/NuRD nucleosome remodeling and deacetylase complex',
                  'MBD3/NuRD nucleosome remodeling and deacetylase complex',
                  'NuRD'),
                 ('Nuclear exosome complex, DIS3-EXOSC10 variant',
                  'Cytoplasmic exosome complex, DIS3L-EXOSC10 variant',
                  'Cytoplasmic exosome complex, DIS3L variant',
                  'Nucleolar exosome complex, EXOSC10 variant',
                  'Exosome complex, DIS3 variant',
                  'RNA exosome'),
                 ('CRL4-DDB2 E3 ubiquitin ligase complex, CUL4A variant ',
                  'CRL4-DDB2 E3 ubiquitin ligase complex, CUL4B variant '),
                 ('General transcription factor complex TFIID, TAF4B variant',
                  'General transcription factor complex TFIID'),
                 ('CKM complex variant 1', 'CKM complex variant 2'),
                 ('SWI/SNF-like EPAFB', 'SWI/SNF-like_EPAFa'),
                 ('CHD8', 'MLL2/3', 'MLL4/WBP7'),
                 ('MLL-HCF', 'COMPASS-like MLL1,2', 'Menin-associated_HMT'),
                 ('Importin complex, KPNA3 variant',
                  'Importin complex, KPNA4 variant',
                  'Importin complex, KPNA2 variant'),
                 ('DNA mismatch repair MutSalpha complex ',
                  'DNA mismatch repair MutSbeta complex'),
                 ('Nuclear cap-binding complex', 'Alternative nuclear cap-binding complex'),
                 ('GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRA-SMARCA2 variant',
                  'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRA-SMARCA4 variant',
                  'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRAL-SMARCA2 variant',
                  'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRAL-SMARCA4 variant',
                  'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRA-SMARCA2 variant',
                  'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRA-SMARCA4 variant',
                  'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRAL-SMARCA2 variant',
                  'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRAL-SMARCA4 variant'
                  ),
                 ('SIN3A histone deacetylase complex', 'SIN3B histone deacetylase complex', 'mSin3A', 'mSin3A-like complex'),
                 }

TO_REMOVE = {
    # Forget about specialised SWI/SNFs
    'Brain-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1A-SMARCA2 variant',
    'Brain-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1A-SMARCA4 variant',
    'Brain-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1B-SMARCA2 variant',
    'Brain-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1B-SMARCA4 variant',
    'Embryonic stem cell-specific SWI/SNF ATP-dependent chromatin remodeling complex',

    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1A-SMARCA2 variant',
    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1A-SMARCA4 variant',
    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1B-SMARCA2 variant',
    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1B-SMARCA4 variant',
    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1A-SMARCA2 variant',
    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1A-SMARCA4 variant',
    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1B-SMARCA2 variant',
    'Muscle cell-specific SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1B-SMARCA4 variant',
    'Neural progenitor-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1A-SMARCA2 variant',
    'Neural progenitor-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1A-SMARCA4 variant',
    'Neural progenitor-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1B-SMARCA2 variant',
    'Neural progenitor-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1B-SMARCA4 variant',
    'Neuron-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1A-SMARCA2 variant',
    'Neuron-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1A-SMARCA4 variant',
    'Neuron-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1B-SMARCA2 variant',
    'Neuron-specific SWI/SNF ATP-dependent chromatin remodeling complex, ARID1B-SMARCA4 variant',
    'nBAF',
    'npBAF',
    'bBAF',

    # These are weird annotations in epifactors
    'SWI/SNF_Brg1(I)',
    'SWI/SNF_Brg1(II)',
    'SWI/SNF_Brm',
    'SWI/SNF BRM-BRG1',

    # Remove WINAC as the paper has been retracted
    'WINAC',

    # Epifactors without PMID
    'NuA4-related complex',
    'CREST-BRG1',

    # Another set of crazy annotations in Epifactors
    'CHD8',
    'MLL2/3',
    'MLL4/WBP7',

    # Let's not have core complexes
    'core HDAC',

    # Replace annotation with manual
    'PRC1',
    'PRC2',

    # We have condensin II only
    'Condensin I complex',

    # Only Cul4b in our data
    'CRL4-DDB2 E3 ubiquitin ligase complex, CUL4B variant ',
    'UV DNA damage recognition complex DBB1-DBB2',  # Covered by CRL4-DDB2

    # Covered by NuRD
    'MeCP1',

    # ES-specific
    'SIN3A histone deacetylase complex, ES cell-specific variant',

    # We do not have ANP32E, which is the key for this complex, other subunits are shared with NuA4
    'SWR',
}

RENAMING_MAP = {
    'ACF|ACF complex': 'ACF',
    'AP-1 transcription factor complex FOS-JUN|AP-1 transcription factor complex FOS-JUN-NFATC2': 'AP-1 FOS-JUN',
    'ATAC|GCN5-containing ATAC complex|PCAF-containing ATAC complex': 'ATAC',
    'B-WICH|B-WICH chromatin remodelling complex': 'B-WICH',
    'BAF|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1A-SMARCA2 variant|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1A-SMARCA4 variant|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1B-SMARCA2 variant|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A-ARID1B-SMARCA4 variant|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1A-SMARCA2 variant|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1A-SMARCA4 variant|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1B-SMARCA2 variant|SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B-ARID1B-SMARCA4 variant': 'BAF',
    'BRCC|BRCC ubiquitin ligase complex': 'BRCC',
    'CAF-1|Chromatin assembly factor 1 complex': 'CAF-1',
    'CHRAC|CHRAC chromatin remodeling complex': 'CHRAC',
    'CKM complex variant 1|CKM complex variant 2': 'CKM',
    'CRL4-DDB2 E3 ubiquitin ligase complex, CUL4A variant ': 'CRL4-DDB2',
    'Calprotectin heterodimer|Calprotectin heterotetramer|iNOS-S100A8/A9 complex': 'Calprotectin/iNOS-S100A8/A9',
    'Cyclin L2-CDK11B(p110) complex|Cyclin L2-CDK11B(p58) complex': 'Cyclin L2-CDK11B',
    'Cytoplasmic exosome complex, DIS3L variant|Cytoplasmic exosome complex, DIS3L-EXOSC10 variant|Exosome complex, DIS3 variant|Nuclear exosome complex, DIS3-EXOSC10 variant|Nucleolar exosome complex, EXOSC10 variant|RNA exosome': 'RNA exosome',
    'E2F1-DP1 transcription factor complex|RB1-E2F1-TFDP1 transcription repressor complex': 'E2F1',
    'Exon junction core complex, MAGOH variant|Exon junction core complex, MAGOHB variant|Exon junction subcomplex MAGOHB-Y14': 'Exon junction',
    'FACT|FACT complex': 'FACT',
    'General transcription factor complex TFIID|General transcription factor complex TFIID, TAF4B variant': 'TFIID',
    'HBO1|HBO1-4.1 histone acetyltransferase complex|HBO1-4.2 histone acetyltransferase complex|HBO1-4.3 histone acetyltransferase complex|HBO1-5.1 histone acetyltransferase complex|HBO1-5.2 histone acetyltransferase complex|HBO1-5.3 histone acetyltransferase complex': 'HBO1',
    'INO80 chromatin remodeling complex|Ino80': 'INO80',
    'L3MBTL1|L3MBTL1 complex': 'L3MBTL1',
    'MBD2/NuRD nucleosome remodeling and deacetylase complex|MBD3/NuRD nucleosome remodeling and deacetylase complex|NuRD': 'NuRD',
    'MORF1 histone acetyltransferase complex|MORF2 histone acetyltransferase complex|MORF3 histone acetyltransferase complex|MOZ/MORF|MOZ1 histone acetyltransferase complex|MOZ2 histone acetyltransferase complex|MOZ3 histone acetyltransferase complex': 'MOZ/MORF',
    'NSL|NSL histone acetyltransferase complex': 'NSL',
    'NoRC|NoRC complex': 'NoRC',
    'NuA4|NuA4 histone acetyltransferase complex': 'NuA4',
    'NuRF|NuRF chromatin remodelling complex': 'NuRF',
    'PBAF|Polybromo-associated SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6A variant|Polybromo-associated SWI/SNF ATP-dependent chromatin remodeling complex, ACTL6B variant': 'PBAF',
    'PCAF|PCAF histone acetylase complex': 'PCAF',
    'Piccolo NuA4 histone acetyltransferase complex |Piccolo_NuA4': 'Piccolo NuA4',
    'Positive transcription elongation factor B, CDK9-cyclinT1 complex': 'P-TEFb',
    'RSF|RSF complex': 'RSF',
    'SAGA|SAGA complex|STAGA': 'SAGA',
    'SMAD2-SMAD3-SMAD4 complex|SMAD2-SMAD4 complex|SMAD3-SMAD4 complex': 'SMAD2-4',
    'SOSS1 complex|SOSS2 complex': 'SOSS1-2',
    'SRCAP|SRCAP histone exchanging complex': 'SRCAP',
    # Note typo in Epifactors!
    'SWI/SNF-like EPAFB|SWI/SNF-like_EPAFa': 'EBAFA/B',
    # 'SWI/SNF BRM-BRG1|SWI/SNF_Brg1(I)|SWI/SNF_Brg1(II)|SWI/SNF_Brm': 'SWI/SNF BRG1/BRM',
    'TFTC histone acetylation complex|TFTC-HAT': 'TFTC',
    'Nuclear origin of replication recognition complex': 'ORC',
    "Importin complex, KPNA2 variant|Importin complex, KPNA3 variant|Importin complex, KPNA4 variant": "Importin",
    "DNA mismatch repair MutSalpha complex |DNA mismatch repair MutSbeta complex": "MutSalpha/beta",
    "CLOCK-BMAL1 transcription complex": "CLOCK-BMAL1",
    "Chromosomal passenger complex": "Chromosomal passenger",
    "Condensin II complex": "Condensin II",
    "Core mediator complex": "Mediator",
    "DNA replication factor C complex": "RFC",
    "Deoxyribonuclease complex MUS81-EME1": "MUS81-EME1",
    "Importin complex": "Importin",
    "Ku70:Ku80 complex": "Ku70:Ku80",
    "MSL histone acetyltransferase complex": "MSL",
    "Menin-JUND transcription inhibition complex": "Menin-JUND",
    "SLX4-TERF2 complex": "SLX4-TERF2",
    "Shelterin complex": "Shelterin",
    "Telomerase holoenzyme complex": "Telomerase holoenzyme",
    "Transcriptional activator Myc-Max complex": "Myc-Max",
    "Transcriptional repressor Mad-Max complex": "Mad-Max",
    "USF1-USF2 upstream stimulatory factor complex": "USF1-USF2",
    "WICH chromatin remodelling complex": "WICH",
    "YAP1-TEAD1 complex": "YAP1-TEAD1",
    "sumoylated E2 ligase complex (SUMO1)": "SUMO1",
    "sumoylated E2 ligase complex (SUMO2)": "SUMO2",
    "mSin3A|mSin3A-like complex": "mSin3A",
    # "NuA4-related complex": "NuA4-related"
    'RING2-FBRS': 'ncPRC1.3/5',
    'RING2-L3MBTL2': 'ncPRC1.6',
    'BCOR': 'ncPRC1.1',

    'COMPASS': 'SET1A/B',
    'COMPASS-like MLL1,2|MLL-HCF|Menin-associated_HMT': 'MLL1/2',
    'COMPASS-like MLL3,4': 'MLL3/4',

    'BTR double Holliday Junction dissolution complex': 'RMI/BLM',
    'CRD-mediated mRNA stability complex': 'IGF2BP1-mRNP',

    'Alternative nuclear cap-binding complex|Nuclear cap-binding complex': 'Nuclear cap-binding complex',
    'DSIF complex': 'DSIF',

    'GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRA-SMARCA2 variant|GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRA-SMARCA4 variant|GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRAL-SMARCA2 variant|GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6A-BICRAL-SMARCA4 variant|GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRA-SMARCA2 variant|GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRA-SMARCA4 variant|GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRAL-SMARCA2 variant|GBAF (SWI/SNF) ATP-dependent chromatin remodeling complex, ACTL6B-BICRAL-SMARCA4 variant': 'GBAF',
    'SIN3A histone deacetylase complex|SIN3B histone deacetylase complex|mSin3A|mSin3A-like complex': 'SIN3A/B',

    'WMM N6-adenosine-methyltransferase complex': 'WMM',
}


# ---------------------------------------------------------------------------
# MY CHANGES - add my own rules here, keep the Lukauskas lists above unchanged
# ---------------------------------------------------------------------------

# tuples of complex names that should become one complex
MY_FORCED_MERGES = set()

# complex names to drop
MY_TO_REMOVE = set()

# 'merged|complex|names' -> 'Short name'
# tip: after a run, check the printed list of merged names that still contain '|'
MY_RENAMING_MAP = {}

ALL_FORCED_MERGES = FORCED_MERGES | MY_FORCED_MERGES
ALL_TO_REMOVE = TO_REMOVE | MY_TO_REMOVE
ALL_RENAMING_MAP = {**RENAMING_MAP, **MY_RENAMING_MAP}


# ---------------------------------------------------------------------------
# Download and protein ID map
# ---------------------------------------------------------------------------

def download_if_missing(url, download_dir):
    """Download a file once and keep a dated copy, so the analysis is reproducible."""
    filename = os.path.join(download_dir, os.path.basename(url))
    if not os.path.exists(filename):
        print(f"Downloading {url}")
        request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request) as response, open(filename, "wb") as out_file:
            out_file.write(response.read())
        with open(os.path.join(download_dir, "download_dates.txt"), "a") as log_file:
            log_file.write(f"{date.today()}\t{url}\n")
    return filename


def get_protein_id_map(data_table_file):
    """
    One row per (UniProt accession, Gene label) detected in my data.
    Replaces get_protein_id_map() from ebi.py, which used the MARCS MaxQuant tables.
    """
    data = pd.read_csv(data_table_file, usecols=[PROTEIN_GROUP_COLUMN, GENE_COLUMN])
    data = data.drop_duplicates()

    # proteins without a gene name keep their protein group as label
    data["Gene label"] = data[GENE_COLUMN].fillna(data[PROTEIN_GROUP_COLUMN])

    # "P1;P2" -> one row per accession
    data["Protein ID"] = data[PROTEIN_GROUP_COLUMN].str.split(";")
    protein_id_map = data.explode("Protein ID")[["Protein ID", "Gene label"]]
    protein_id_map["Protein ID"] = protein_id_map["Protein ID"].str.strip().str.split("-").str[0]

    return protein_id_map.drop_duplicates()


# ---------------------------------------------------------------------------
# Complex Portal (ebi.py)
# ---------------------------------------------------------------------------

def extract_ebi(ebi_file, protein_id_map):

    ebi_complexes = pd.read_csv(ebi_file, sep="\t")
    ebi_complexes = ebi_complexes.rename(columns={"#Complex ac": "Complex accession"}).set_index(
        "Complex accession")

    ebi_memberships = ebi_complexes[
        "Identifiers (and stoichiometry) of molecules in complex"].str.split("|", expand=True).stack()
    # pandas >= 3 keeps the empty cells from expand=True after stack(), older pandas dropped them
    ebi_memberships = ebi_memberships.dropna()
    # Remove stoichiometry information, e.g. "P12345(2)" -> "P12345"
    ebi_memberships = ebi_memberships.str.replace(r"\(\d+\)", "", regex=True)
    ebi_memberships.index.names = [ebi_memberships.index.names[0], "Subunit"]
    ebi_memberships.name = "UniProt ID"

    # Remove identifiers that have ':' in them, such as 'CHEBI:smth'
    ebi_memberships = ebi_memberships[~ebi_memberships.str.contains(":")]

    # Remove isoform-specific identifiers, such as "O00159-3"
    ebi_memberships = ebi_memberships.str.split("-").str[0]

    # Get only complexes that have more than one subunit
    more_than_one_subunit = ebi_memberships.groupby(level="Complex accession").size() > 1
    more_than_one_subunit = more_than_one_subunit[more_than_one_subunit].index
    ebi_memberships = ebi_memberships.loc[list(more_than_one_subunit)]

    # Merge EBI complexes with my identifiers
    ebi_merged = pd.merge(ebi_memberships.reset_index(), protein_id_map,
                          left_on="UniProt ID", right_on="Protein ID", how="left")

    # Add complex name to the output
    ebi_merged = ebi_merged.join(ebi_complexes["Recommended name"], on="Complex accession")

    return ebi_merged


# ---------------------------------------------------------------------------
# EpiFactors (epifactors.py)
# ---------------------------------------------------------------------------

def parse_complex_members(entry):
    entry = entry.strip(", ")

    # some entries are entered badly in their system, for instance the one below:
    bad_mappings = {"(PHC1_HUMAN, PHC2_HUMAN, PHC3_HUMAN)": "(PHC1_HUMAN|PHC2_HUMAN|PHC3_HUMAN)"}

    for bad_mapping, correct in bad_mappings.items():
        if bad_mapping in entry:
            entry = entry.replace(bad_mapping, correct)

    items = entry.split(",")
    parsed_items = []

    for item in items:
        item = item.strip()

        # "X?" = facultative subunit
        facultative = False
        if item.endswith("?"):
            facultative = True
            item = item.rstrip("?")

        # "(A|B|C)" = interchangeable subunits
        if item.startswith("("):
            subitems = item.strip("()+").split("|")
            for subitem in subitems:
                subitem = subitem.strip()
                sub_facultative = facultative
                if subitem.endswith("?"):
                    sub_facultative = True
                    subitem = subitem.rstrip("?")
                parsed_items.append([subitem, True, sub_facultative])
        else:
            parsed_items.append([item, False, facultative])

    return pd.DataFrame(parsed_items, columns=["UniProt entry", "interchangeable", "facultative"])


def extract_epifactors(complexes_file, genes_file, protein_id_map):

    genes = pd.read_csv(genes_file).replace("#", pd.NA)
    complexes = pd.read_csv(complexes_file).replace("#", pd.NA)

    complexes = complexes.rename(columns={"Group_name": "Complex group",
                                          "Complex_name": "Complex name",
                                          "UniProt_ID": "UniProt entry"})
    genes = genes.rename(columns={"UniProt_AC": "Protein ID",
                                  "UniProt_ID": "UniProt entry",
                                  "HGNC_symbol": "HGNC symbol"})

    complexes = complexes.dropna(subset=["UniProt entry"])
    complexes = complexes.set_index(["Complex group", "Complex name"])

    errorneous_data = [
        # They list CERF twice, once with SWI/SNF, once with ISWI. The ISWI group has incorrect "Protein" annotation
        ("ISWI", "CERF")
    ]
    complexes = complexes.loc[complexes.index.difference(errorneous_data)]
    # Assert that all complex names are unique
    assert len(complexes) == len(complexes.reset_index()["Complex name"].unique())

    memberships = []
    for index, row in complexes.iterrows():
        parsed = parse_complex_members(row["UniProt entry"])
        for key, value in zip(complexes.index.names, index):
            parsed[key] = value
        memberships.append(parsed)

    memberships = pd.concat(memberships).drop_duplicates()

    # UniProt entry name (e.g. SMC1A_HUMAN) -> UniProt accession -> my Gene label
    # (the original mapped via HGNC IDs from the MARCS gene table)
    memberships = pd.merge(memberships, genes[["UniProt entry", "Protein ID", "HGNC symbol"]],
                           how="left", on="UniProt entry")
    memberships = pd.merge(memberships, protein_id_map, how="left", on="Protein ID")

    # See whether the complex is complete/partial or missing from data
    counts = memberships.groupby(["Complex group", "Complex name"])[["Gene label", "Protein ID"]].count()

    def assign_type(row):
        if row["Gene label"] == 0:
            return "missing"
        elif row["Gene label"] < row["Protein ID"]:
            return "partial"
        else:
            return "complete"

    complex_presence = counts.apply(assign_type, axis=1)
    complex_presence.name = "complex_presence"
    memberships = memberships.join(complex_presence, on=["Complex group", "Complex name"])

    return memberships


# ---------------------------------------------------------------------------
# Merge everything (curated.py)
# ---------------------------------------------------------------------------

def load_ebi_complexes(ebi_file, protein_id_map):
    ebi_complex_memberships = extract_ebi(ebi_file, protein_id_map)
    ebi_coverage = ebi_complex_memberships.groupby("Complex accession")["Gene label"].nunique()
    ebi_nonzero_coverage = ebi_coverage[ebi_coverage >= MIN_IDENTIFIABLE_SUBUNITS]

    ebi_complex_memberships = ebi_complex_memberships[
        ebi_complex_memberships["Complex accession"].isin(ebi_nonzero_coverage.index)]

    ebi_joint_format = ebi_complex_memberships[["Recommended name", "UniProt ID",
                                                "Gene label", "Complex accession"]].copy()
    ebi_joint_format["Complex accession"] = "ebi:" + ebi_joint_format["Complex accession"]

    ebi_joint_format = ebi_joint_format.rename(columns={"Recommended name": "Complex",
                                                        "UniProt ID": "Member identifier",
                                                        "Complex accession": "Source"})
    return ebi_joint_format


def load_epifactors_complexes(complexes_file, genes_file, protein_id_map):
    epifactors_complex_memberships = extract_epifactors(complexes_file, genes_file, protein_id_map)
    epifactors_coverage = epifactors_complex_memberships.groupby("Complex name")["Gene label"].nunique()
    epifactors_nonzero_coverage = epifactors_coverage[
        epifactors_coverage >= MIN_IDENTIFIABLE_SUBUNITS]

    epifactors_nonzero = epifactors_complex_memberships[
        epifactors_complex_memberships["Complex name"].isin(epifactors_nonzero_coverage.index)]

    epifactors_joint_format = epifactors_nonzero[["Complex name", "UniProt entry", "Gene label"]].copy()
    epifactors_joint_format["Source"] = "epifactors:" + epifactors_joint_format["Complex name"]

    epifactors_joint_format = epifactors_joint_format.rename(columns={"Complex name": "Complex",
                                                                      "UniProt entry": "Member identifier"})
    return epifactors_joint_format


def match_manual_gene(row, my_gene_labels):
    """
    Find my Gene label for a manual entry.
    The Lukauskas 'Gene label' was a MARCS label (e.g. 'RPS10/RPS10-NUDT3'),
    'Member identifier' is usually the gene symbol, so try both.
    """
    candidates = [row["Member identifier"]] + str(row["Gene label"]).lstrip("-").split("/")
    for candidate in candidates:
        if candidate in my_gene_labels:
            return candidate
    return pd.NA


def load_manual_complexes(protein_id_map):
    manual = pd.concat([pd.read_csv(LUKAUSKAS_MANUAL_FILE), pd.read_csv(MY_MANUAL_FILE)],
                       ignore_index=True)
    my_gene_labels = set(protein_id_map["Gene label"])

    # rows starting with '-' remove a protein from a complex
    is_removal = manual["Gene label"].fillna("").str.startswith("-")
    manual["Gene label"] = manual.apply(match_manual_gene, axis=1, my_gene_labels=my_gene_labels)

    manual_removals = manual[is_removal]
    manual_additions = manual[~is_removal]

    n_found = manual_additions["Gene label"].notna().sum()
    print(f"Manual complexes: {n_found}/{len(manual_additions)} members detected in my data")

    return manual_additions, manual_removals


def merge_complex(joint, new_name):
    joint_nulls = joint[joint["Gene label"].isnull()]
    joint_nonnulls = joint[~joint["Gene label"].isnull()]

    def join_unique(values):
        return "|".join(pd.unique(values.dropna().astype(str)))

    grouped = joint_nonnulls.groupby("Gene label").agg({"Source": join_unique,
                                                        "Member identifier": join_unique})
    grouped = grouped.reset_index()

    grouped = pd.concat([joint_nulls, grouped], ignore_index=True)
    grouped["Complex"] = new_name
    return grouped


def merge_complexes_according_to_rules(full_complexes):

    forced_merges = set()
    for complexes_to_merge in ALL_FORCED_MERGES:
        for name_a in complexes_to_merge:
            for name_b in complexes_to_merge:
                if name_a != name_b:
                    forced_merges.add((name_a, name_b))

    seen_complexes = set(ALL_TO_REMOVE)

    complex_tables = dict(tuple(full_complexes.groupby("Complex")))
    complex_genes = {name: set(table["Gene label"].dropna()) for name, table in complex_tables.items()}

    full_complexes_merged = []
    for complex_a, subdf_a in complex_tables.items():
        if complex_a in seen_complexes:
            continue
        seen_complexes.add(complex_a)

        to_merge = [subdf_a]
        for complex_b, subdf_b in complex_tables.items():
            if complex_a == complex_b or complex_b in seen_complexes:
                continue

            equal = complex_genes[complex_a] == complex_genes[complex_b]
            if equal or (complex_a, complex_b) in forced_merges:
                seen_complexes.add(complex_b)
                to_merge.append(subdf_b)

        if len(to_merge) == 1:
            full_complexes_merged.append(to_merge[0])
        else:
            joint = pd.concat(to_merge, ignore_index=True)
            new_complex_name = "|".join(sorted(joint["Complex"].unique()))
            full_complexes_merged.append(merge_complex(joint, new_name=new_complex_name))

    full_complexes_merged = pd.concat(full_complexes_merged, ignore_index=True)
    print(f"Complexes after merging EpiFactors and EBI: {full_complexes_merged['Complex'].nunique():,}")
    return full_complexes_merged


def merge_with_manual(full_complexes, manual_memberships, manual_removals):

    full_with_manual = pd.concat([full_complexes, manual_memberships], ignore_index=True)

    # drop (Complex, Gene label) pairs listed as removals
    removal_pairs = set(zip(manual_removals["Complex"], manual_removals["Gene label"]))
    keep = [(complex_name, gene) not in removal_pairs
            for complex_name, gene in zip(full_with_manual["Complex"], full_with_manual["Gene label"])]
    full_with_manual = full_with_manual[keep]

    cleaned = []
    for complex_name, subdata in full_with_manual.groupby("Complex"):
        cleaned.append(merge_complex(subdata.copy(), new_name=complex_name))

    return pd.concat(cleaned, ignore_index=True)


def load_complex_matrix(curated_complexes, gene_id_subset, min_n=2, collapse_indistinguishable=True):
    """
    Matrix where rows are the genes in gene_id_subset and columns are True/False
    for the gene being in a complex.

    min_n: a complex needs at least min_n genes from gene_id_subset to become a column
    collapse_indistinguishable: complexes with identical columns are joined into one ('A/B')
    """
    complex_matrix = curated_complexes.dropna(subset=["Gene label"])
    complex_matrix = complex_matrix.drop_duplicates(subset=["Complex", "Gene label"])
    complex_matrix = complex_matrix.set_index(["Complex", "Gene label"])
    complex_matrix["value"] = True

    complex_matrix = complex_matrix["value"].unstack("Complex")
    complex_matrix = complex_matrix.reindex(gene_id_subset).fillna(False).astype(bool)

    complex_counts = complex_matrix.sum()
    complex_matrix = complex_matrix.loc[:, complex_counts >= min_n]

    if collapse_indistinguishable:
        # the original used a networkx graph; identical columns can be grouped directly
        groups = {}
        for complex_name in complex_matrix.columns:
            key = tuple(complex_matrix[complex_name])
            groups.setdefault(key, []).append(complex_name)

        collapsed = {}
        for names in groups.values():
            names = sorted(names)
            collapsed["/".join(names)] = complex_matrix[names[0]]

        complex_matrix = pd.DataFrame(collapsed, index=complex_matrix.index)
        complex_matrix.columns.name = "Complex"

    return complex_matrix


def process_complexes(data_table_file, output_dir, download_dir):

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(download_dir, exist_ok=True)

    ebi_file = download_if_missing(COMPLEX_PORTAL_URL, download_dir)
    epifactors_complexes_file = download_if_missing(EPIFACTORS_COMPLEXES_URL, download_dir)
    epifactors_genes_file = download_if_missing(EPIFACTORS_GENES_URL, download_dir)

    protein_id_map = get_protein_id_map(data_table_file)
    print(f"Proteins in my data: {protein_id_map['Gene label'].nunique():,}")

    ebi_complex_memberships = load_ebi_complexes(ebi_file, protein_id_map)
    epifactors_complex_memberships = load_epifactors_complexes(
        epifactors_complexes_file, epifactors_genes_file, protein_id_map)
    manual_memberships, manual_removals = load_manual_complexes(protein_id_map)

    full_complexes = pd.concat([ebi_complex_memberships, epifactors_complex_memberships],
                               ignore_index=True)

    full_complexes = merge_complexes_according_to_rules(full_complexes)
    full_complexes["Complex"] = full_complexes["Complex"].map(lambda name: ALL_RENAMING_MAP.get(name, name))

    complete_complexes = merge_with_manual(full_complexes, manual_memberships, manual_removals)

    # same rule as for the databases: keep complexes with >= 2 detected subunits
    coverage = complete_complexes.groupby("Complex")["Gene label"].nunique()
    keep_complexes = coverage[coverage >= MIN_IDENTIFIABLE_SUBUNITS].index
    complete_complexes = complete_complexes[complete_complexes["Complex"].isin(keep_complexes)]
    complete_complexes = complete_complexes.sort_values(by=["Complex", "Gene label"])
    print(f"Complexes (including manual): {complete_complexes['Complex'].nunique():,}")

    complex_memberships_str = (complete_complexes.dropna(subset=["Gene label"])
                               .groupby("Gene label")["Complex"]
                               .apply(lambda names: ";".join(sorted(names.unique()))))

    complete_complexes.to_csv(os.path.join(output_dir, "curated_complexes.csv"), index=False)
    complex_memberships_str.to_csv(os.path.join(output_dir, "complex_memberships.csv"))

    # merged names without a short name -> candidates for MY_RENAMING_MAP
    unnamed = sorted(name for name in complete_complexes["Complex"].unique() if "|" in name)
    if unnamed:
        print(f"\n{len(unnamed)} merged complexes without a short name (add to MY_RENAMING_MAP):")
        for name in unnamed:
            print(f"  {name}")

    return complete_complexes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build a curated protein complex table for my data.")
    parser.add_argument("--data-table", required=True,
                        help=f"CSV with '{PROTEIN_GROUP_COLUMN}' and '{GENE_COLUMN}' columns")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--download-dir", required=True,
                        help="where Complex Portal and EpiFactors files are saved")
    args = parser.parse_args()

    process_complexes(args.data_table, args.output_dir, args.download_dir)
