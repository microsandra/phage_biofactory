# Salmonella phages

This folder contains the analysis scripts for the Salmonella-infecting phages in the biofactory study. It covers sequencing read quality, assembly, genome assessment, isolate selection, taxonomy and functional annotation.

## Sequencing data and genome selection

The starting data for reanalysis are the raw sequencing reads for the 12 phages deposited in the NCBI Sequence Read Archive (SRA).

In the original study, dRep cluster membership guided manual isolate selection. Preference was given to isolates whose assemblies contained a single phage contig classified as complete by CheckV. The script `s11_genome_selection` lists the original assembly contig IDs for the 12 selected phages.

## Workflow

The scripts are numbered according to the order of analyses performed in the study.

| Scripts | Analysis |
| --- | --- |
| s00–s01 | Raw and filtered read quality reports, trimming and filtering |
| s02–s05 | Metagenomic assembly, CheckV assessment and extraction of complete genomes |
| s06 | Two dRep analyses at 95% ANI and 85% minimum alignment coverage, and 98% ANI and 99% minimum alignment coverage |
| s07–s10 | Genome annotation, feature summaries, lifestyle and host predictions for the complete genome collection |
| s11 | Manual selection recorded as a list of contig IDs |
| s12–s13 | Taxonomic classification and network visualization for the selected genomes |
| s14–s18 | Selected-genome annotation and a merged protein table combining Pharokka, DePP and SpikeHunter results |
| s19 | Anti-defense annotation, reported separately from the merged protein table |

Taxonomic classification also used the [TaxMyPhage web interface](https://phagecompass.ku.dk/). The network figure uses the resources in `vcontact3_legend/`.

## Software versions

| Software | Version or commit |
| --- | --- |
| FastQC | 0.12.1 |
| MultiQC | 1.3 |
| fastp | 0.23.2 |
| SPAdes | 4.2.0 |
| CheckV | 1.0.3 |
| SeqKit | 2.10.1 |
| dRep | 3.6.2 |
| Pharokka | 1.8.1 |
| BACPHLIP | 0.9.6 |
| iPHoP | 1.4 |
| vConTACT3 | 3.1.4 |
| TaxMyPhage | 3.3.6 |
| DePP | [`b2ac502`](https://github.com/DamianJM/Depolymerase-Predictor/commit/b2ac502f27489be6ef912945930a80631dfc0140) |
| SpikeHunter | [`12a926a`](https://github.com/nlm-irp-jianglab/SpikeHunter/commit/12a926a27d56dd614e431084508dc7aede13c43a) |
| DefenseFinder | 2.0.1 |

## Database versions

| Database | Version |
| --- | --- |
| CheckV | 1.5 |
| Pharokka (PHROGs, VFDB and CARD) | 1.8.0 |
| iPHoP | v226 (`Jun_2025_pub_rw`) |
| vConTACT3 | v230 |
| DefenseFinder models | [Reference release 2.0.2](https://github.com/mdmparis/defense-finder-models/releases/tag/2.0.2) |

## Reproducibility notes

- Most scripts use Bash, Grid Engine and Conda. Relative paths assume the project root. Some database and installation paths are specific to the original servers.
- SpikeHunter was run on a separate GPU server.
