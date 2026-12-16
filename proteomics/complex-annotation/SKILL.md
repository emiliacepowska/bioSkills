---
name: bio-proteomics-complex-annotation
description: Annotates proteins detected in IP-MS / AP-MS / pulldown proteomics data with known protein complexes, following the MARCS curation method (Lukauskas et al.) - merges EBI Complex Portal and EpiFactors complexes, defines each complex only by subunits detected in the data, keeps complexes with at least 2 detected subunits, merges complexes with identical detected subunits and known variants (BAF, NuRD, SAGA, ...) with manual rules, renames them to short names, and adds manually curated complexes (cohesin, PRC1/2, spliceosome, ...). Use when asking which complexes the enriched interactors belong to, labelling complex members on volcano plots, or building a gene x complex matrix. Statistics of the hit list are differential-abundance; PPI networks are database-access/interaction-databases; GO cellular component enrichment is pathway-analysis/go-enrichment.
tool_type: python
primary_tool: pandas
---

## Version Compatibility

Reference examples tested with: pandas 3.1, Python 3.12+ (Complex Portal and EpiFactors downloads from December 2026)

Before using code patterns, verify installed versions match. If versions differ:
- Python: `pip show <package>` then `help(module.function)` to check signatures

If code throws ImportError, AttributeError, or TypeError, introspect the installed
package and adapt the example to match the actual API rather than retrying.

# Protein Complex Annotation -- Curated Complexes Defined by What the Data Can See

**"Which complexes do my IP-MS hits belong to?"** -> Build one curated table of complexes from EBI Complex Portal and EpiFactors (plus a manual list), restricted to subunits detected in the data, then join it to the results table.
- `examples/build_complex_table.py` -- download, parse, merge, curate; writes `curated_complexes.csv` (one row per complex member) and `complex_memberships.csv` (one row per protein, complexes joined with `;`)
- `load_complex_matrix()` in the same file -- gene x complex True/False matrix, identical complexes collapsed

The method, the merge/removal/rename rules and the manual complex list are taken from the MARCS paper code by Saulius Lukauskas (see Attribution). Keep them unchanged and put project-specific changes in the `MY_*` variables and `my_manual_complexes.csv`.

## The Key Idea -- A Complex Is Only What You Can Detect

Databases list many variants of the same complex (8 BAF variants, 14 PRC2.1 variants, cohesin with STAG1 or STAG2). Mass spec cannot tell most of them apart. So:
1. Each complex is defined only by its subunits **detected in the data**.
2. Complexes with **fewer than 2 detected subunits** are dropped -- one protein is not evidence for a complex.
3. Complexes with **identical detected subunits** are merged automatically (names joined with `|`).
4. Known variants are merged with manual rules (`FORCED_MERGES`), even if their detected subunits differ.
5. Merged names are replaced with short names (`RENAMING_MAP`, e.g. all BAF variants -> `BAF`).
6. Manually curated complexes are added (`lukauskas_manual_complexes.csv`), and rows starting with `-` remove a protein from a complex.

Because of step 1, the same code gives a different complex table for every dataset. Build it per dataset (or once for the union of detected proteins if datasets will be compared).

## Sources

| Source | File | Content | Member IDs |
|---|---|---|---|
| EBI Complex Portal | `complextab/9606.tsv` | Curated human complexes, many variants | UniProt accession + stoichiometry, `P12345(2)` |
| EpiFactors | `EpiGenes_complexes.csv`, `EpiGenes_main.csv` | Chromatin / epigenetic complexes | UniProt entry names, `SMC1A_HUMAN`; `X?` facultative, `(A\|B)` interchangeable |
| Manual (Lukauskas) | `examples/lukauskas_manual_complexes.csv` | 860 rows: cohesin, PRC1/2 subtypes, spliceosome, ribosome, Pol I-III, ... | gene symbols; sources CORUM, DOIs, UniProt searches |
| Manual (mine) | `examples/my_manual_complexes.csv` | Project-specific additions/removals | same columns |

Download URLs (2026): `https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv` (the 2019 `homo_sapiens.tsv` path is gone), `https://epifactors.autosome.org/public_data/current/EpiGenes_complexes.csv` and `EpiGenes_main.csv`. The script saves the files once and logs the download date in `download_dates.txt`.

## Running It

```bash
python build_complex_table.py \
    --data-table preprocessing/data_tables/HCT_Rat_2025_150mM_data_table.csv \
    --output-dir results/complexes/HCT_Rat_2025_150mM \
    --download-dir annotation/complexes_downloads
```

The data table needs a protein group column (`PG.ProteinGroups`, accessions separated by `;`) and a gene column (`Gene`). Change `PROTEIN_GROUP_COLUMN` / `GENE_COLUMN` at the top of the script for other formats (e.g. MaxQuant `Majority protein IDs` / `Gene names`).

Output `curated_complexes.csv`:

| Column | Meaning |
|---|---|
| `Complex` | Curated complex name |
| `Member identifier` | ID(s) in the source databases, joined with `\|` |
| `Gene label` | Protein in my data (empty = subunit not detected) |
| `Source` | `ebi:CPX-...`, `epifactors:...` or a DOI, joined with `\|` |

## Using the Table Downstream

```python
import pandas as pd

limma_results = pd.read_csv("results/IgG_enrichment/statistics_tables/HCT_Rat_2025_150mM_limma_stats_full.csv")
memberships = pd.read_csv("results/complexes/HCT_Rat_2025_150mM/complex_memberships.csv")

# one column with all complexes of each protein
annotated = limma_results.merge(memberships, left_on="Gene", right_on="Gene label", how="left")

# complex coverage: how many detected subunits of each complex are enriched
curated = pd.read_csv("results/complexes/HCT_Rat_2025_150mM/curated_complexes.csv")
enriched_genes = set(annotated.loc[annotated["adj.P.Val"] < 0.05, "Gene"])
coverage = curated.dropna(subset=["Gene label"]).groupby("Complex")["Gene label"].agg(
    detected="nunique",
    enriched=lambda genes: len(set(genes) & enriched_genes))
coverage = coverage.sort_values("enriched", ascending=False)
```

A complex with most of its detected subunits enriched is stronger evidence than a single enriched subunit. For a formal test, use Fisher's exact test per complex with the **detected proteins as the background** and BH correction (see experimental-design/multiple-testing).

## My Changes

Space for project-specific rules. Keep the Lukauskas lists unchanged and add here, so the difference stays visible:
- `MY_FORCED_MERGES`, `MY_TO_REMOVE`, `MY_RENAMING_MAP` in `build_complex_table.py`
- `examples/my_manual_complexes.csv` (columns `Complex, Member identifier, Gene label, Source`; `-GENE` in `Gene label` removes it)

Notes:
- (add changes and the reason for each one here)

## Pitfalls

### Complex Portal names changed since 2019
The rename keys are exact strings of merged names. Many Complex Portal names changed since the 2019 MARCS download (e.g. `Nuclear origin of replication recognition complex` -> `Nuclear origin recognition complex`, `NuRF chromatin remodelling complex` -> `NuRF chromatin remodeling complex`, new cohesin STAG1/STAG2 variants). Those complexes keep long `A|B|C` names. The script prints every merged name still containing `|` -- add short names for them to `MY_RENAMING_MAP`.

### Rename keys depend on the dataset
A merged name only contains the variants that survived filtering in THIS dataset. If only 2 of 8 BAF variants have >= 2 detected subunits, the merged name differs from the `RENAMING_MAP` key and is not renamed. Check the printed list for every new dataset.

### pandas 3 `stack()` keeps empty cells
`str.split("|", expand=True).stack()` dropped the padding NaNs in pandas < 3; pandas 3 keeps them, which adds empty member rows to every complex. The script calls `.dropna()` after `stack()`.

### Manual list was made for MARCS data
The Lukauskas manual complexes were curated for nucleosome pulldowns in HeLa (MARCS). Members not detected in my data stay as rows with an empty `Gene label`, and complexes with < 2 detected subunits are dropped at the end. The original raised an error for undetected manual members; this version prints how many were found.

### Map by accession, not by gene symbol
Database members are matched by UniProt accession (Complex Portal) or entry name -> accession (EpiFactors), against every accession in the protein group. Gene symbols are only used for the manual list. Protein groups with several accessions match if any accession is a member.

### Interchangeable and facultative subunits
EpiFactors marks optional (`?`) and alternative (`(A|B)`) subunits; the parser keeps the flags but the curated table treats all of them as members. An alternative subunit counts towards the >= 2 rule.

## Attribution and License

Method, curation rules (`FORCED_MERGES`, `TO_REMOVE`, `RENAMING_MAP`) and `lukauskas_manual_complexes.csv` are adapted from Saulius Lukauskas, MARCS publication code: https://github.com/lukauskas/publications-lukauskas-2024-marcs (`00-main-results/src/snapanalysis/external/complexes/`, `data/raw/manual_complexes.xlsx`). That work is licensed **CC BY-NC-SA 4.0**, so this skill folder is too (see `LICENSE.md`), unlike the MIT-licensed rest of the repository.

## References

- Lukauskas S, et al. (2024) Decoding chromatin states by proteomic profiling of nucleosome readers. *Nature*. (MARCS)
- Meldal BHM, et al. (2015) The complex portal -- an encyclopaedia of macromolecular complexes. *Nucleic Acids Res* 43:D479-D484. doi:10.1093/nar/gku975
- Medvedeva YA, et al. (2015) EpiFactors: a comprehensive database of human epigenetic factors and complexes. *Database* bav067. doi:10.1093/database/bav067

## Related Skills

- proteomics/differential-abundance -- produces the hit list to annotate
- data-visualization/volcano-and-ma-plots -- colour or label complex members
- data-visualization/heatmaps-clustering -- heatmaps split by complex
- database-access/interaction-databases -- PPI networks, hu.MAP / BioPlex complexes
- pathway-analysis/go-enrichment -- GO cellular component (`ont = "CC"`) as a broader check
- experimental-design/multiple-testing -- BH correction for complex enrichment tests
