# TSG-Maps

## Dependencies

Install [uv](https://docs.astral.sh/uv/getting-started/installation/) if you don't have it installed yet.

```{bash}
wget -qO- https://astral.sh/uv/install.sh | sh
```

## Usage

Run scripts through `uv` with:
```{bash}
# Run individual scripts as module
uv run python -m tsg_maps.download
```

## References and Datasets
- studies.txt - cBioPortal curated list of non-redundant studies (https://www.cbioportal.org/)
- cancerGeneList.tsv - source OncoKB (https://www.oncokb.org/cancer-genes), downloaded 20th Nov 2026
- oncokb-annotator - source (https://github.com/oncokb/oncokb-annotator)
