# Depositing the MAG catalogue with ENA

The 9,999 strain-level genomes and the reads behind them are in the European
Nucleotide Archive under BioProject PRJEB93893. Per-genome accessions are in
Supplementary Table S1 of the mobilome paper. These scripts are what put them
there, and they are here because submitting ten thousand MAGs has a few traps
that cost us time.

- A MAG may not carry a metagenome taxon. The source sample keeps
  `human gut metagenome`; each MAG takes the taxon of the organism it
  represents, resolved by `93_ena_taxonomy_map.R`.
- A collection date is required and differs between subjects. The first
  attempt failed on exactly this.
- A contig-type assembly needs at least two sequences. Sixty-four of these
  genomes are a single contig; `submit_single_contig.sh` declares that
  sequence in a chromosome list, which meets the requirement without claiming
  that binning established a complete molecule.
- Coverage must be a positive number. Per-genome coverage was never computed
  here, so every submission carries a nominal 30.0 and the paper says so.

## Files

| file | what it does |
|---|---|
| `90_ena_inventory.R` | Inventory of what exists before submission |
| `91_ena_map_accessions.R` | Subject to ENA sample accession |
| `93_ena_taxonomy_map.R` | A taxon per MAG. ENA refuses a MAG carrying a metagenome taxon |
| `submit_assemblies.sh` | webin-cli submission of the assemblies |
| `submit_single_contig.sh` | Single-contig genomes, which a contig-type assembly refuses. Declared with a chromosome list |

