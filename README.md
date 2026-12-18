# Comparative Genomics of Leptospira borgpetersenii Using OrthoFinder

## Overview

This repository contains a reproducible bioinformatics workflow
for comparative genomic analysis of Leptospira borgpetersenii
and related Leptospira isolates.

The workflow integrates bacterial genome annotation, protein
orthology inference, orthogroup characterization, and
pangenome visualization.

Analyses were designed for execution on a Linux-based
high-performance computing (HPC) cluster using SLURM.

## Research Objectives

1. Identify orthologous protein groups across Leptospira genomes.
2. Characterize conserved and accessory orthogroups.
3. Examine variation in gene-family copy numbers.
4. Evaluate pangenome growth using Heaps' law.
5. Visualize orthogroup presence and absence across isolates.
6. Support downstream comparative genomics and phylogenetics.

---

## 1. Software and Dependencies

### Genome Annotation and Orthology Analysis

| Software | Version | Purpose |
|----------|---------|---------|
| Bakta | 1.12.1 | Bacterial genome annotation |
| Bakta database | Light | Functional annotation database |
| OrthoFinder | 3.1.2 | Orthogroup and orthologue inference |
| DIAMOND | Environment-dependent | Protein sequence similarity |
| FAMSA | Environment-dependent | Multiple sequence alignment |
| FastTree | Environment-dependent | Phylogenetic inference |
| Conda | Environment-dependent | Software environment management |

The original OrthoFinder analysis used DIAMOND, FAMSA,
and FastTree.

### Visualization Dependencies

- Python 3
- pandas
- NumPy
- Matplotlib
- Seaborn
- SciPy

The visualization script uses these packages to analyze
OrthoFinder gene-count tables and generate figures.

---

## 2. Computational Resources

The pipeline was designed for execution on the University
of Connecticut HPC infrastructure using SLURM.

### SLURM Resource Configuration

| Resource | Configuration |
|----------|---------------|
| Scheduler | SLURM |
| Compute nodes | 1 |
| Tasks | 1 |
| CPUs per task | 8 |
| Requested memory | 32 GB |
| Requested wall time | 24 hours |
| Quality of service | general |
| Environment | phylo310 |

These values describe the requested resources for the
combined Bakta-OrthoFinder script, not measured peak usage.

Actual resource consumption depends on genome number,
protein count, sequence similarity, and analysis settings.

### Original OrthoFinder Run

The original analysis was executed on October 17, 2026.

| Parameter | Recorded value |
|-----------|----------------|
| OrthoFinder version | 3.1.2 |
| Input genomes | 18 |
| Input format | Protein FASTA (.faa) |
| Search program | DIAMOND |
| Alignment program | FAMSA |
| Tree inference | FastTree |
| Scoring matrix | BLOSUM62 |
| Gap opening penalty | 11 |
| Gap extension penalty | 1 |
| Start time | 14:55:11 |
| Completion time | 15:48:33 |
| Runtime | Approximately 53 minutes |

The original command was:

    orthofinder -f .

The original log does not establish the allocated CPU count,
requested RAM, or peak memory consumption.

### Resource Monitoring

Completed SLURM jobs can be evaluated using:

    sacct -j JOB_ID \
      --format=JobID,JobName,Elapsed,AllocCPUS,ReqMem,MaxRSS,State

Replace JOB_ID with the relevant SLURM job identifier.

MaxRSS should be interpreted carefully for jobs containing
multiple processes or job steps.

---

## 3. Input Data

The workflow supports assembled bacterial genomes in
FASTA format.

### Illumina Assemblies

| Sample | Assembly software | Input |
|--------|-------------------|-------|
| 1597 | SPAdes | contigs.fasta |
| 2310 | SPAdes | contigs.fasta |
| 2402 | SPAdes | contigs.fasta |
| 2403 | SPAdes | contigs.fasta |

### Oxford Nanopore Assemblies

| Sample | Assembly software | Input |
|--------|-------------------|-------|
| 1279 | Flye | assembly.fasta |
| 4793 | Flye | assembly.fasta |
| 9357 | Flye | assembly.fasta |
| 14064 | Flye | assembly.fasta |

These eight assemblies form the input set for the newer
combined annotation and orthology workflow.

Only quality-checked assemblies should be used for
comparative genomic analysis.

Nanopore assemblies should be polished when necessary
before protein-coding gene prediction.

---

## 4. Genome Annotation Using Bakta

Bakta predicts and annotates bacterial genomic features,
including protein-coding sequences.

The workflow uses Bakta version 1.12.1 with the light
annotation database.

### Conda Environment

Activate the existing analysis environment:

    conda activate phylo310

Verify the installation:

    bakta --version

### Bakta Light Database

Download the database using:

    mkdir -p ~/Genomic_Data/databases

    bakta_db download \
      --output ~/Genomic_Data/databases \
      --type light

The database is downloaded once and reused across genomes.

The database version and location should be recorded for
reproducibility.

### Example Annotation

    bakta \
      --db /path/to/db-light \
      --threads 8 \
      --prefix SAMPLE \
      --output annotation_output \
      genome.fasta

The database path must point to a valid, compatible
Bakta light database installation.

### Important Bakta Outputs

| File extension | Description |
|----------------|-------------|
| .faa | Predicted protein sequences |
| .ffn | Nucleotide sequences of annotated features |
| .gff3 | Genomic feature annotations |
| .gbff | GenBank-format annotations |
| .tsv | Tabular annotation results |

Protein FASTA files (.faa) are collected for OrthoFinder.

All genomes should be annotated using the same Bakta
version and database to minimize annotation-related
differences between samples.

---

## 5. Orthology Inference Using OrthoFinder

OrthoFinder identifies orthogroups and orthologous
relationships across multiple species or isolates.

### Input

One protein FASTA file per genome.

Example:

    proteins_all/
        1597_Illumina.faa
        2310_Illumina.faa
        2402_Illumina.faa
        2403_Illumina.faa
        1279_Nanopore.faa
        4793_Nanopore.faa
        9357_Nanopore.faa
        14064_Nanopore.faa

### Execution

    orthofinder \
      -f proteins_all/ \
      -t 8 \
      -a 8

Parameters:

- -f: Directory containing protein FASTA files.
- -t: Number of threads for sequence searches.
- -a: Number of threads for internal analyses.

The original October 17 analysis used the default
OrthoFinder command without explicit thread parameters.

### Principal Outputs

| Output | Description |
|--------|-------------|
| Orthogroups.tsv | Orthogroup membership |
| Orthogroups.GeneCount.tsv | Gene-copy counts per orthogroup |
| Orthogroups_SingleCopyOrthologues.txt | Single-copy orthogroups |
| Orthogroups_UnassignedGenes.tsv | Unassigned genes |
| Orthologues/ | Pairwise orthologue relationships |
| Gene_Trees/ | Inferred gene trees |
| Species_Tree/ | Inferred species phylogeny |

Output availability and directory structure may vary
according to OrthoFinder settings.

---

## 6. Orthogroup and Pangenome Visualization

The Visualization.py script processes OrthoFinder's
Orthogroups.GeneCount.tsv file.

Three visualizations are generated.

### A. Orthogroup Expansion Bubble Plot

Examines the relationship between:

- Orthogroup frequency across genomes.
- Total gene-copy number.
- Variation in gene-family abundance.

Total gene-copy number should not be interpreted as
the number of gene duplications.

Output:

    bubble_orthogroup_expansion.png

### B. Orthogroup Presence/Absence Heatmap

Displays the distribution of orthogroups across genomes.

- Presence: At least one gene assigned to an orthogroup.
- Absence: No gene assigned to that orthogroup.

The visualization helps identify broadly conserved
and variably distributed orthogroups.

Output:

    orthogroup_presence_absence_heatmap.png

### C. Heaps' Law Pangenome Growth

Examines cumulative orthogroup discovery as genomes
are progressively added to the analysis.

The implemented model is:

    P(n) = k * n^alpha

Where:

- P(n): Cumulative number of observed orthogroups.
- n: Number of genomes sampled.
- k: Fitted scaling coefficient.
- alpha: Fitted growth exponent.

The visualization uses 100 randomized genome orders
to reduce dependence on arbitrary input ordering.

A power-law curve is fitted to the mean accumulation
trajectory.

The fitted exponent provides a descriptive measure
of pangenome growth within the sampled dataset.

It should not independently establish whether the
species pangenome is open or closed.

Output:

    heaps_law_pangenome.png

---

## 7. Running the Visualization Script

Install the required Python packages:

    pip install pandas numpy matplotlib seaborn scipy

Run:

    python Visualization.py \
      --input /path/to/Orthogroups.GeneCount.tsv \
      --output plots/

The script generates three PNG figures at 300 DPI.

All plots use colorblind-conscious color palettes.

The script excludes OrthoFinder's Total column when
calculating genome-level statistics.

---

## 8. Repository Structure

    Orthofinder_for_L_Borgpetersenii/
    |
    +-- from_fasta_files/
        |
        +-- Orthofinder.sh
        |
        +-- Visualization.py
        |
        +-- README.md

Orthofinder.sh:
    Genome annotation and orthology workflow.

Visualization.py:
    Orthogroup and pangenome visualization.

README.md:
    Workflow documentation and reproducibility notes.

---

## 9. Workflow Reproducibility

To reproduce the analysis:

1. Obtain assembled bacterial genome FASTA files.
2. Complete assembly quality-control assessments.
3. Preserve copies of the validated assemblies.
4. Activate the phylo310 Conda environment.
5. Configure the Bakta light database.
6. Annotate genomes using Bakta.
7. Collect protein FASTA files.
8. Run OrthoFinder.
9. Extract Orthogroups.GeneCount.tsv.
10. Execute Visualization.py.
11. Review and interpret the resulting figures.

For reproducibility, record:

- Genome accession numbers or sample identifiers.
- Assembly software and versions.
- Assembly quality metrics.
- Bakta version and database release.
- OrthoFinder version and parameters.
- Python package versions.
- SLURM job identifiers.
- CPU and memory allocations.
- Actual runtime and peak memory consumption.

---

## 10. Scientific Limitations

### Genome Completeness

Orthogroup inference depends on the quality and
completeness of the input genome assemblies.

Missing or fragmented genes can affect orthogroup
assignments.

### Annotation Consistency

Different annotation pipelines may produce different
protein predictions.

Using a consistent annotation workflow reduces
technical variation.

### Sequencing Technology

Illumina and Nanopore assemblies may differ in
fragmentation and residual sequencing errors.

These differences should be evaluated before
comparing gene-family distributions.

### Pangenome Interpretation

Orthogroup accumulation depends on:

- Sample size.
- Genome diversity.
- Annotation consistency.
- Assembly completeness.
- Genome sampling order.

Results from a limited genome collection should
not be generalized to the entire species without
additional evidence.

---

## 11. Project Applications

This workflow supports:

- Comparative bacterial genomics.
- Orthologue identification.
- Gene-family characterization.
- Pangenome analysis.
- Phylogenetic inference.
- Investigation of genomic diversity among
  Leptospira isolates.

---

## Author

Rosemary Moyo

University of Connecticut

GitHub: Makiki69
