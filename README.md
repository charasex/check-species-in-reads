# check-species-in-reads

A Snakemake workflow to verify species identity and screen for cross-species contamination in paired-end sequencing reads "PoolSeq". 

The pipeline supports two selectable approaches configured via `config/config.yaml`:
1. **Taxonomic classification (`kraken`)**: Builds a custom Kraken2 database from a reference FASTA (e.g., BOLD) and classifies paired-end reads.
2. **Targeted k-mer assembly & alignment (`kmer`)**: Extracts k-mers with `kmtricks`, retrieves matching reads via `back_to_sequences`, assembles them with `SPAdes`, and aligns contigs against a custom BOLD `BLASTn` database.

---

## Repository Structure

```text
check-species-in-reads/
├── run_snakemake.sh           # Bash script to run in background the pipeline
├── environment.yaml           # For creating automatically the adapted conda environment 
├── profiles/
    └── slurm/config.yaml      # Snakemake profile for SLURM
├── config/
│   ├── config.yaml            # Workflow parameters and paths
│   └── samples.tsv            # Sample metadata sheet (species, sex, R1, R2)
└── workflow/
    ├── snakefile              # Main workflow entry point
    ├── envs/
    │   ├── kmer.yaml          # Conda environment for the k-mer workflow
    │   ├── kraken.yaml        # Conda environment for the Kraken2 workflow
    │   └── r_plots.yaml       # Conda environment with package R for plot
    ├── rules/
    │    ├── checksum.smk         # Rules for check the integrity of input
    │    ├── kmers.smk            # Rules for kmtricks, SPAdes, and BLASTn
    │    ├── kraken.smk           # Rules for Kraken2 DB creation and classification
    │    ├── quality_summary.smk  # Rules for the quality verdict (JSON) of each sample
    │    └── plot_result.smk      # Rules for plotting result of output of kraken and blast
    └── scripts/
        ├── plot_result_blast.R    # Script for generate plot
        ├── plot_result_kraken.R   # Script for generate plot
        └── quality_summary.R      # Script that decides GOOD/BAD and writes the JSON
```

---

## Prerequisites

* [Conda](https://docs.conda.io/en/latest/) or [Mamba](https://mamba.readthedocs.io/)
* [Snakemake](https://snakemake.readthedocs.io/) (tested with Snakemake v9.27.1)

All bioinformatics dependencies (`kraken2`, `kmtricks`, `back_to_sequences`, `spades`, `blast`) are automatically installed and managed per rule via `--use-conda`.

---

## Installation

First you have to clone the github repository where you wish to run analyses.
```bash
git clone https://github.com/charasex/check-species-in-reads.git
cd check-species-in-reads
```

You can use directly the same environment than mine with:
```bash
conda env create -f snakemake.yaml
conda activate snakemake 
```
* **Note**: Or create your own environment that work with my pipeline.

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
* **Quality verdict** (see [Quality verdict](#quality-verdict)):
  * **Per sample**: `<OUTDIR>/<species_id>/PoolSeq_check/<species>_<sex>_quality.json`
  * **All samples**: `<OUTDIR>/PoolSeq_quality_summary.json` and `<OUTDIR>/PoolSeq_quality_summary.tsv`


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


### Results

Blast method:

<img width="800" height="400" alt="detection_contamination_blast" src="https://github.com/user-attachments/assets/b596fd79-9ba0-4aac-be56-19c3e8ad0d38" />

Kraken method:

<img width="800" height="400" alt="kraken_taux_et_proportion" src="https://github.com/user-attachments/assets/db87d38a-234d-438f-ab24-a977e1c6817d" />


## Quality verdict

The plots have to be read by eye. In addition, the workflow now gives an **automatic verdict** for each sample:
is the PoolSeq the expected species, and if not, is it a **contamination** or the **wrong species**?
The verdict is computed from the same Kraken2 report and/or BLAST table as the plots, with the same filters,
so the plots and the verdict always describe the same numbers.

### Output files

| File | Content |
| :--- | :--- |
| `<OUTDIR>/<species>/PoolSeq_check/<species>_<sex>_quality.json` | verdict of one sample (details below) |
| `<OUTDIR>/PoolSeq_quality_summary.json` | the verdicts of all samples in one file |
| `<OUTDIR>/PoolSeq_quality_summary.tsv` | one line per sample, can be opened in Excel / LibreOffice |

### How the verdict is decided

The expected species is the `species_id` of `config/samples.tsv`. For each tool, the signal of every species is converted to
a percentage (Kraken2: k-mers assigned at species level; BLAST: sequenced bases of the contigs, i.e. contig length x coverage).

| `status` | `quality` | Rule (default thresholds) |
| :--- | :---: | :--- |
| `OK` | `GOOD` | expected species >= 50 % **and** other species < 2 % (1 foreign individual out of 50) |
| `CONTAMINATION` | `BAD` | expected species >= 50 % **but** other species >= 2 % |
| `WRONG_SPECIES` | `BAD` | expected species < 50 %: another species dominates |
| `NO_DATA` | `UNKNOWN` | empty Kraken2 report, or no BLAST hit passing the filters (>= 150 bp, >= 95 % identity) |

* Other species below 1 % are considered background noise and are **not** counted as contamination
  (Kraken2 can assign a few reads to close relatives).
* With `tools: both`, the **most severe** verdict of the two tools is kept (`WRONG_SPECIES` > `CONTAMINATION` > `OK`).
  If the two tools disagree, `tools_agree` is `false` and `needs_review` is `true`: look at the plots of this sample.
* Species names are compared ignoring case and `_` vs space. If the name of your species in the NCBI taxonomy used by Kraken2
  is different from your `species_id` (synonym), declare it with `quality: aliases:` (see below), otherwise the
  expected species would be counted as absent.

### Example of `*_quality.json`

```json
{
  "sample": "Leporinus_acutidens_M",
  "expected_species": "Leporinus acutidens",
  "sex": "M",
  "quality": "GOOD",
  "status": "OK",
  "tools_agree": true,
  "needs_review": false,
  "message": "Species confirmed: Leporinus acutidens dominates the reads. kraken: Leporinus acutidens 99.0%, other species 1.0% | blast: Leporinus acutidens 99.4%, other species 0.6%",
  "thresholds": { "max_contamination_pct": 2, "min_target_pct": 5, "noise_floor_pct": 0.5, "min_kraken_assigned": 100 },
  "kraken": {
    "status": "OK", "unit": "k-mers",
    "target_pct": 98.99, "contamination_pct": 1.01, "noise_pct": 0,
    "dominant_species": "Leporinus friderici", "dominant_pct": 1.01,
    "top_species": [
      { "species": "Leporinus acutidens", "value": 9800, "pct": 98.99, "is_target": true },
      { "species": "Leporinus friderici", "value": 100,  "pct": 1.01,  "is_target": false }
    ]
  },
  "blast": { "status": "OK", "unit": "bases", "target_pct": 99.426, "contamination_pct": 0.574, "...": "same fields as kraken, plus n_contigs per species" }
}
```

* `quality`: the short answer (`GOOD`, `BAD` or `UNKNOWN`).
* `status`: the reason (`OK`, `CONTAMINATION`, `WRONG_SPECIES`, `NO_DATA`).
* `kraken` / `blast`: detail per tool (absent if the tool was not run). `top_species` lists the 10 main species.
* `thresholds`: the values used, so a verdict can always be interpreted later.

### Changing the thresholds (optional)

The defaults above are used if nothing is written. To change them, add this block to `config/config.yaml`:

```yaml
quality:
  max_contamination_pct: 2   # % of other species from which the sample is called CONTAMINATION (2 % = 1/50)
  min_target_pct: 50         # below this % of the expected species -> WRONG_SPECIES
  noise_floor_pct: 1         # other species below this % are ignored (noise)
  min_kraken_assigned: 100   # minimum species-level k-mers for Kraken2 to be trusted
  # aliases:                 # optional: other names of a species in the taxonomy
  #   Leporinus_acutidens: ["Other name in NCBI taxonomy"]
```

> **Note:** these thresholds are a choice, not a measured limit. Calibrate `max_contamination_pct` with the control samples
> of the section [tested fiability of tools](#tested-fiability-of-tools): it must be above what the negative control (`0/30`)
> shows, and below the proportion you want to detect (`1/30` = 3.3 %).

### Run the script alone

The script can also be used outside Snakemake, on any Kraken2 report / BLAST table:

```bash
Rscript workflow/scripts/quality_summary.R \
  --species Leporinus_acutidens --sex M \
  --kraken Leporinus_acutidens_M_kraken.report \
  --blast  Leporinus_acutidens_M_blast_output.tsv \
  --out    Leporinus_acutidens_M_quality.json
```

`--kraken` and `--blast` are optional (at least one is required). The thresholds can be given as options
(`--max_contamination_pct 2 --min_target_pct 5 --noise_floor_pct 0.5 --min_kraken_assigned 100 --aliases "Name 1,Name 2"`).
Requires R with the packages `dplyr`, `stringr` and `jsonlite` (already in `workflow/envs/r_plots.yaml`).


---
## TODO
- add section testing
- change placeholder to have something more reliable
