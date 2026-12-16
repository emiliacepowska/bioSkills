#!/bin/bash

# Folder where Claude looks for skills
DEST="/Users/emilia.cepowska/Desktop/ATCC_cell_lines/MS/IP_MS_analysis_pipeline/.claude/skills"
mkdir -p "$DEST"

# Go to the downloaded bioSkills repo
cd /Users/emilia.cepowska/Desktop/Bioinformatics/bioSkills

# Skills I want to install
SKILLS=(
    # --- workflows ---
    workflows/proteomics-pipeline
    # workflows/multi-omics-pipeline
    # workflows/biomarker-pipeline

    # --- proteomics ---
    proteomics/data-import
    proteomics/proteomics-qc
    proteomics/protein-inference
    proteomics/quantification
    proteomics/differential-abundance
    # proteomics/peptide-identification
    # proteomics/ptm-analysis
    proteomics/dia-analysis
    # proteomics/spectral-libraries

    # --- pathway / enrichment (for interactor lists) ---
    pathway-analysis/go-enrichment
    # pathway-analysis/gsea
    # pathway-analysis/kegg-pathways
    # pathway-analysis/reactome-pathways
    pathway-analysis/enrichment-visualization

    # --- protein interactions / databases ---
    database-access/interaction-databases
    database-access/uniprot-access
    data-visualization/network-visualization

    # --- statistics / design ---
    experimental-design/multiple-testing
    experimental-design/batch-design
    # experimental-design/power-analysis

    # --- visualization ---
    data-visualization/volcano-and-ma-plots
    data-visualization/heatmaps-clustering
    data-visualization/distribution-plots
    # data-visualization/upset-plots
    data-visualization/dimensionality-reduction-plots
    data-visualization/statistical-annotation
    data-visualization/multipanel-figures
    data-visualization/ggplot2-fundamentals
    data-visualization/matplotlib-fundamentals

    # --- reporting ---
    # reporting/quarto-reports
    reporting/rmarkdown-reports
    reporting/jupyter-reports
    reporting/publication-tables
    reporting/figure-export
)

for skill_path in "${SKILLS[@]}"
do
    category=$(dirname "$skill_path")             # proteomics
    skill_name=$(basename "$skill_path")          # data-import
    folder_name="bio-${category}-${skill_name}"   # bio-proteomics-data-import

    rm -rf "$DEST/$folder_name"                   # remove old copy so reinstalling works cleanly
    cp -r "$skill_path" "$DEST/$folder_name"      # copies the whole folder, including examples
    echo "Installed $folder_name"
done
