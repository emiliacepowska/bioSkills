# Complex Annotation - Usage Guide

## Overview
Annotate proteins from IP-MS / AP-MS / pulldown experiments with known protein complexes, using the MARCS curation method (Lukauskas et al.): EBI Complex Portal + EpiFactors + a manual complex list, restricted to subunits detected in the data, with variants merged and renamed to short names.

## Prerequisites
```bash
pip install pandas
```

## Quick Start
Tell your AI agent what you want to do:
- "Build the curated complex table for my HCT_Rat_2025_150mM dataset"
- "Which complexes do my enriched LRWD1 interactors belong to?"
- "Add complex names to my limma results table"
- "How many cohesin subunits are detected and how many are enriched?"
- "Label cohesin and ORC members on my volcano plot"

## Example Prompts

### Building the table
> "Run build_complex_table.py on my preprocessing data table and save the output in results/complexes/."

> "The script printed merged complexes without short names. Help me add the important ones to MY_RENAMING_MAP."

### Interpreting hits
> "Join complex_memberships.csv to my limma results and list the complexes with the most enriched subunits."

> "Test which complexes are over-represented among my enriched proteins, with detected proteins as background."

### My own changes
> "Add the ORCA/LRWD1-ORC complex to my_manual_complexes.csv with the source DOI."

> "Remove a complex I don't trust and write down why in the My Changes section."

## What the Agent Will Do
1. Download Complex Portal and EpiFactors files once (dated copy in the download folder).
2. Map database members to the proteins in my data table by UniProt accession.
3. Keep complexes with >= 2 detected subunits, merge identical and known-variant complexes, rename them.
4. Add the Lukauskas manual complexes and my own manual complexes.
5. Save `curated_complexes.csv` and `complex_memberships.csv`, and print merged names that still need a short name.
6. Join the table to the statistics results for interpretation and plots.

## Tips
- Build the table per dataset, because complexes are defined by detected subunits.
- Keep the Lukauskas lists unchanged; put changes in `MY_*` variables and `my_manual_complexes.csv`.
- Check the printed `A|B|C` names after every run -- database names change over time.
- This folder is CC BY-NC-SA 4.0 (adapted from the MARCS code), not MIT.
