# check-species-in-reads

A Snakemake workflow to verify species identity and screen for cross-species contamination in paired-end sequencing reads "PoolSeq". 

The pipeline supports two selectable approaches configured via `config/config.yaml`:
1. **Taxonomic classification (`kraken`)**: Builds a custom Kraken2 database from a reference FASTA (e.g., BOLD) and classifies paired-end reads.
2. **Targeted k-mer assembly & alignment (`kmer`)**: Extracts k-mers with `kmtricks`, retrieves matching reads via `back_to_sequences`, assembles them with `SPAdes`, and aligns contigs against a custom BOLD `BLASTn` database.

---

## Repository Structure

```text
check-species-in-reads/
├── snakefile                  # Main workflow entry point
├── run_snakemake.sh           # Bash script to run in background the pipeline
├── config/
│   ├── config.yaml            # Workflow parameters and paths
│   └── samples.tsv            # Sample metadata sheet (species, sex, R1, R2)
└── workflow/
    ├── envs/
    │   ├── kmer.yaml          # Conda environment for the k-mer workflow
    │   ├── kraken.yaml        # Conda environment for the Kraken2 workflow
    │   └── r_plots.yaml       # Conda environment with package R for plot
    ├── rules/
    │    ├── checksum.smk       # Rules for check the integrity of input
    │    ├── kmers.smk          # Rules for kmtricks, SPAdes, and BLASTn
    │    ├── kraken.smk         # Rules for Kraken2 DB creation and classification
    │    └── plot_result.smk    # Rules for plotting result of output of kraken and blast
    └── scripts/
        ├── plot_result_blast.R    # Script for generate plot
        └── plot_result_kraken.R   # Script for generate plot
```

---

## Prerequisites

* [Conda](https://docs.conda.io/en/latest/) or [Mamba](https://mamba.readthedocs.io/)
* [Snakemake](https://snakemake.readthedocs.io/) (tested with Snakemake v9.27.1)

All bioinformatics dependencies (`kraken2`, `kmtricks`, `back_to_sequences`, `spades`, `blast`) are automatically installed and managed per rule via `--use-conda`.

---

## Configuration

### 1. Sample Sheet (`samples.tsv`)
Create a tab-separated file (`samples.tsv`) at the folder `config/` of the repository linking each `(species_id, sex)` pair to its raw FASTQ files:

```tsv
species_id	sex	R1	R2
Leporinus_acutidens	M	Leporinus_acutidens_male-LACU-M_R1_001.fastq.gz	Leporinus_acutidens_male-LACU-M_R2_001.fastq.gz
Leporinus_acutidens	F	Leporinus_acutidens_female-LACU-F_R1_001.fastq.gz	Leporinus_acutidens_female-LACU-F_R2_001.fastq.gz
Leporinus_friderici	M	Leporinus_friderici_male-LFRI_M_R1_001.fastq.gz	Leporinus_friderici_male-LFRI_M_R2_001.fastq.gz
Leporinus_friderici	F	Leporinus_friderici_female-LFRI_F_R1_001.fastq.gz	Leporinus_friderici_female-LFRI_F_R2_001.fastq.gz
```

> **Note:** Input reads are expected to be located at `<wdir>/<species_id>/PoolSeq/MGX/<R1|R2>`.
> 
> You need to modify the path of your input in config file and also adapt the path above

### 2. Workflow Configuration (`config/config.yaml`)

```yaml
# Base directory containing species folders
wdir: "/path/to/data/raw"
outdir: "/paht/to/result/output"

# Workflow mode: "kraken" or "kmer"
tools: "both" #or use specific kraken or kmer

# Reference FASTA file (e.g., BOLD database)
BOLD: "/path/to/BOLD_reference.fasta" # for Kraken
BOLD_blast: "/path/to/BOLD_reference_blast.fasta" # 
# K-mer mode specific settings
kmer_size: 21
```

---
## Database

For the both methods the workflow create 2 database. One for each method, for that we need apropriate file !

### Kraken2

The `BOLD_Characiformes_basename.fasta` is for Kraken. You need to incorporate the NCBI ID of taxonomy in the format
`Name_species|kraken:taxid|NCBI_ID ...`

example:
```text
>Leporinus_friderici_1|kraken:taxid|137515 GBOL231417 | Leporinus friderici | PAG0082 |  | French Guiana | Loca (Cottic$
TTTGGTGCTTGAGCCGGAATAGTTGGCACAGCCCTCAGCCTCCTAATTCGAGCAGAGCTTAGTCAACCCGGGTCCCTTCTAGGTGACGATCAAATTTATAATGTTATCGTTACCGCACA$
>Leporinus_friderici_2|kraken:taxid|137515 GBOL231717 | Leporinus friderici | PAG0480 |  | French Guiana | Papa??chton $
GGTGCTTGAGCCGGAATAGTTGGCACAGCCCTCAGCCTCCTAATTCGAGCAGAGCTTAGTCAACCCGGGTCCCTTCTAGGTGACGATCAAATTTATAATGTTATCGTTACCGCACATGC$
>Leporinus_friderici_3|kraken:taxid|137515 GBOL231517 | Leporinus friderici | PAG0094 |  | French Guiana | Loca (Cottic$
GGTGCTTGAGCCGGAATAGTTGGCACAGCCCTCAGCCTCCTAATTCGAGCAGAGCTTAGTCAACCCGGGTCCCTTCTAGGTGACGATCAAATTTATAATGTTATCGTTACCGCACATGC$
```

### BLAST
the `BOLD_Characiformes_db.fasta` is for BLAST. you need just simple fasta file with `>Name_species_BOLDID` you can replace the Bold ID by what you want, just keep in mind to have differente index for the same species.

example:
```text
>Leporinus_friderici_GBOL231417
TTTGGTGCTTGAGCCGGAATAGTTGGCACAGCCCTCAGCCTCCTAATTCGAGCAGAGCTTAGTCAACCCGGGTCCCTTCTAGGTGACGATCAAATTTATAATGTTATCGTTACCGCACATGCTTTCGTAATAATCTTCTTCATAGTGATACCGATCATAATTGGGGGCTTCGGAAACTGACTAGTCCCACTAATGATTGGCGCACCCGATATGGCATTTCCGCGAATAAATAACATAAGCTTCTGACTACTACCCCCATCTTTTCTCCTCCTCCTAGCATCTTCCGGAGTAGAGGCCGGAGCCGGAACAGGTTGAACTGTCTACCCACCGCTTGCTGGAAACTTGGCCCACGCAGGCGCTTCCGTCGACCTTACTATCTTCTCCCTGCATCTCGCCGGTGTCTCCTCCATTCTTGGGGCTATTAATTTTATTACAACGATTATTAACATAAAACCCCCAGCCATCTCACAATATCAAACCCCCTTATTTGTCTGGGCCGTCCTAATTACAGCAGTGCTCCTTCTCCTCTCACTACCCGTACTAGCTGCCGGGATTACTATGCTTCTAACAGACCGAAACCTCAATACCACATTCTTTGACCCGGCAGGAGGAGGAGACCCAATTCTCTACCAACACCTATCCTGATTCTTTGGCCAC
>Leporinus_friderici_GBOL231717
GGTGCTTGAGCCGGAATAGTTGGCACAGCCCTCAGCCTCCTAATTCGAGCAGAGCTTAGTCAACCCGGGTCCCTTCTAGGTGACGATCAAATTTATAATGTTATCGTTACCGCACATGCTTTCGTAATAATCTTCTTCATAGTGATACCGATCATAATTGGGGGCTTCGGAAACTGACTAGTCCCACTAATGATTGGCGCACCCGATATGGCATTTCCGCGAATAAATAACATAAGCTTCTGACTACTACCCCCATCTTTTCTCCTCCTCCTAGCATCTTCCGGAGTAGAGGCCGGAGCCGGAACAGGTTGAACTGTCTACCCACCGCTTGCTGGAAACTTGGCCCACGCAGGCGCTTCCGTCGACCTTACTATCTTCTCCCTGCATCTCGCCGGTGTCTCCTCCATTCTTGGGGCTATTAATTTTATTACAACGATTATTAACATAAAACCCCCAGCCATCTCACAATATCAAACCCCCTTATTTGTCTGGGCCGTCCTAATTACAGCAGTGCTCCTTCTCCTCTCACTACCCGTACTAGCTGCCGGGATTACTATGCTTCTAACAGACCGAAACCTCAATACCACATTCTTTGACCCGGCAGGAGGAGGAGACCCAATTCTCTACCAACACCTATTCTGATTCTTTGGCCACCCC
```
## Usage

### 1. Dry-run (check DAG, commands and path without executing)
```bash
snakemake -n -p
```

### 2. Run the workflow
```bash
snakemake --use-conda --conda-frontend mamba --cores 10 --printshellcmds

# or use bash script for that
sbatch run_snakemake.sh
```

### 3. Switch between tools via the command line
You can override the `tools` parameter without editing `config/config.yaml`:

```bash
# Run the Kraken2 workflow
snakemake --use-conda --cores 10 --config tools=kraken

# Run the K-mer + SPAdes + BLASTn workflow
snakemake --use-conda --cores 10 --config tools=kmer
```


## Outputs

* **Databases** (built once in the repository root and reused across runs):
  * `CustomFishDB/` (Kraken2 index)
  * `CustomBlastBoldDB/` (BLASTn nucleotide index)
* **Per-sample results** (written inside `<wdir>/<species_id>/`):
  * **Kraken2 mode**: `<OUTDIR>/PoolSeq_check/<species>_<sex>_kraken.report`
  * **K-mer mode**: `<OUTDIR>/PoolSeq_check/<species>_<sex>_blast_output.tsv` (tabular BLASTn `outfmt 6` results of assembled contigs against BOLD)
* **Per-sample Plot**
  * **For kraken2**: `<OUTDIR>/PoolSeq_check/plots/<species>_<sex>_kraken.png`
  * **For K-mer mode**: `<OUTDIR>/PoolSeq_check/plots/<species>_<sex>_blast.png`


## tested fiability of tools
We have tested the confidence, the specificity and sensibility of our methods to see if we can trust the result. 
In this case, we create 5 sample (based on pool of 30 individus):

| Condition | Composition (Contaminant / target) | Proportion of contaminant expected | Role |
| :--- | :--- | :---: | :--- |
| **`0/30`** (`0:30`) | 0 *L. friderici* + 30 *L. acutidens* | **0,0 %** (`0.00`) | Negative control (pure target species) |
| **`1/30`** (`1:30`) | 1 *L. friderici* + 29 *L. acutidens* | **3,3 %** (`0.03`) | Low contamination (1 individu) |
| **`5/30`** (`5:30`) | 5 *L. friderici* + 25 *L. acutidens* | **16,7 %** (`0.17`) | Medium contamination |
| **`15/30`** (`15:30`) | 15 *L. friderici* + 15 *L. acutidens* | **50,0 %** (`0.50`) | 50%/50% of contaminant and target |
| **`30/0`** (`30:0`) | 30 *L. friderici* + 0 *L. acutidens* | **100,0 %** (`1.00`) | reverse positive control (pure contaminant) |


### results

Blast method:

<img width="800" height="400" alt="detection_contamination_blast" src="https://github.com/user-attachments/assets/b596fd79-9ba0-4aac-be56-19c3e8ad0d38" />

Kraken method:

<img width="800" height="400" alt="kraken_taux_et_proportion" src="https://github.com/user-attachments/assets/db87d38a-234d-438f-ab24-a977e1c6817d" />





---
TODO:
- faire un script qui permet de directement dire que les données sont OK !
