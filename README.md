# TSG-Maps

![Python](https://img.shields.io/badge/Python-3B719F?style=for-the-badge&logo=python&logoColor=white)
![uv](https://img.shields.io/badge/uv-291c2d?style=for-the-badge&logo=uv&logoColor=DE5FE9)

<p align="center">
  <img src="https://encrypted-tbn0.gstatic.com/images?q=tbn:ANd9GcSrseY5zWRNP6-1WVnqynMzT7XqSgHHTd2g6DI3K_l94o48rKT-ymNDXPc&s=10" alt="CNIO" width="50%">
  &nbsp;&nbsp;&nbsp;&nbsp;
  <img src="https://encrypted-tbn0.gstatic.com/images?q=tbn:ANd9GcQzo79rryvNNZNO5w_4uejUh0-naK_E7LGyFUX7427zpRft6A0qjIPsQs_g&s=10" alt="Wellcome Sanger Institute" width="30%">
</p>

Mapping deep mutational scanning (DMS) variants of tumor suppressor genes (TSG) to cancer patient mutations.

## Pre-requisites

Install [uv](https://docs.astral.sh/uv/getting-started/installation/) if you don't have it installed yet.

```bash
wget -qO- https://astral.sh/uv/install.sh | sh
```

## Installation

```bash
# Clone repository and submodules
git clone --recurse-submodules https://github.com/young-sudo/tsg-map.git

# Change directory
cd tsg-map

# Create virtual environment and install dependencies from uv.lock
uv sync
# (dev) enable pre-commit hooks
uv run pre-commit install
```

## Usage

Run scripts through `uv` with:
```bash
# Run individual scripts as modules
uv run python -m tsg_maps.<name_of_module>
```

> [!NOTE]
> Full pipeline is not available yet.
> Modules are python scripts found in `src/tsg_maps`

### API token

Annotation with OncoKB requires an API token. Register at [oncokb.org](https://www.oncokb.org/account/register) and copy the token from your [account settings](https://www.oncokb.org/account/settings), then create a local `.env` file from the template (`.env.example`):

```bash
cp .env.example .env
# then edit .env and replace the placeholder
ONCOKB_API_TOKEN=<your-token-here>
```

> [!NOTE]
> `.env` is git-ignored, but still NEVER EVER commit your token.
> If working with Coding Agents change permissions so that `.env` file is never read.

## Configuration and Data Flow

Gene name and cBioPortal study name lists are read from these files in `config` directory:
- `genes.txt` - list of genes of interest tested through DMS
- `studies.txt` - list of curated non-redundant study list from cBioPortal

cBioPortal fetch results are saved under `data/raw/cbioportal` directory in files:
- `mutations.tsv` - mutations in selected genes across selected studies (mostly somatic; a few germline)
- `samples.tsv` - all profiled samples in selected studies (used as the denominator)

Mutation table is converted into MAF format and saved `data/processed/cbioportal` in:
- `mutations.maf`


> [!NOTE]
> For now the names of these files are fixed (they will be overwritten every time the program is run)

## Package Overview

- `download.py` - Download mutation calls from cBioPortal (TODO: extend to other databases)
- `to_maf.py` - Convert to MAF for OncoKB annotation
- `annotate_oncokb.py` - Wrapper for annotation with `oncokb-annotator`
- `prep_dms.py` - Process DMS data
- `map_dms.py` - Map DMS variants onto annotated database mutations, with driver labels
- `summarise.py` - Per-gene summary table
- TODO: Further processing/analyses

## TODO

First result - share of DMS variants that are potential drivers, per gene

- Re-run the summary with the flagged libraries (`B3`, `Medium_Slow`) dropped
- Run the full 63-gene pipeline (annotation of all genes not yet completed)
- (optional) Annotate all DMS variants directly with `oncokb-annotator`


> [!NOTE]
> Only cBioPortal is supported for now. Other mutation databases are planned.

DMS EDA (before the join)

- Batch effects - replicate agreement, differences between `source` and `library`
- Overlapping measurements - same variant in more than one library or source

Later analyses (following the reference R pipeline)

- Clinical data download - survival, sex, age, cancer type
- Gene panel coverage - correct denominators and true WT groups
- Sample deduplication across studies
- Counts per consortium and saturation analysis
- ROC - do DMS scores separate drivers from non-drivers
- Binning DMS scores into classes
- Survival - Cox per cancer type, KM/forest plots, regression

## Workflow

- Will start with a simple Makefile, possibly move to Nextflow

## Logging

Logs are by default stored in a `logs/` directory relative to the current working directory.

## References and Datasets
- studies.txt - cBioPortal curated list of non-redundant studies (https://www.cbioportal.org/)
- cancerGeneList.tsv - source OncoKB (https://www.oncokb.org/cancer-genes), downloaded 20th Nov 2026
- oncokb-annotator - source (https://github.com/oncokb/oncokb-annotator)
