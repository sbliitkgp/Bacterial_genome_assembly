# Bacterial_genome_assembly

Codes used for assembly and annotation of a *Bacillus stercoris* genome, followed by pangenomic, phylogenomic, selection pressure, and salt-stress growth curve analyses.

## Repository Structure

### 'Genome_assembly'

Contains codes for:
1. pre-processing of Illumina paired-end reads and Nanopore reads obtained from a *Bacillus stercoris* strain
2. the assembly of genome from the pre-processed reads, and subsequent scaffolding
3. annotation of the assembled genome
4. phylogenomic analysis
5. structural and functional comparison of genomic features with closely-related strains

### 'dN_dS'

Contains codes for:
1. the calculation of *dN-dS* metric (selection pressure analysis) for orthologous protein-coding genes across multiple genomes
2. functional enrichment analysis of a set of genes

Also contains the gene-pathway association file for *Bacillus subtilis* 168, as curated from SubtiWiki database

### 'Growth_curve'

Contains code and an example data file for processing of growth curve experiment data across various NaCl concentrations.
