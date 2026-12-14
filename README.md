# TSG-Maps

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
# Run individual scripts as module
uv run python -m tsg_maps.download
```

> [!NOTE]
> Full pipeline is not available yet

## Configuration

- `genes.txt`
- `studies.txt`

> [!NOTE]
> For now the names of configuration files are fixed

## References and Datasets
- studies.txt - cBioPortal curated list of non-redundant studies (https://www.cbioportal.org/)
- cancerGeneList.tsv - source OncoKB (https://www.oncokb.org/cancer-genes), downloaded 20th Nov 2026
- oncokb-annotator - source (https://github.com/oncokb/oncokb-annotator)
