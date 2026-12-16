# License for this skill folder

This folder (`proteomics/complex-annotation/`) is licensed under the
Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License
(CC BY-NC-SA 4.0): https://creativecommons.org/licenses/by-nc-sa/4.0/

It is adapted from the MARCS publication code by Saulius Lukauskas:
https://github.com/lukauskas/publications-lukauskas-2024-marcs
- `00-main-results/src/snapanalysis/external/complexes/` (ebi.py, epifactors.py, curated.py)
- `00-main-results/data/raw/manual_complexes.xlsx` (converted to `examples/lukauskas_manual_complexes.csv` without changes)

Changes made: current download links, protein mapping from my data table by UniProt accession,
CSV output, pandas 3 fixes, networkx replaced with pandas grouping, final >= 2 detected subunits
filter after adding manual complexes, and space for my own rules (`MY_*` variables,
`my_manual_complexes.csv`).

The rest of the bioSkills repository is MIT-licensed; that license does not apply to this folder.
