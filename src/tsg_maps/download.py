import logging
from pathlib import Path

import pandas as pd
import requests

from tsg_maps.utils.log import setup_logging

log = logging.getLogger(__name__)

# the recommended bravado and cbio_py are old
API = "https://www.cbioportal.org/api"
CONFIG = Path("config")
OUT = Path("data/raw/cbioportal")


def read_list(path):
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def call_api(session, method, path, **kwargs):
    response = session.request(method, f"{API}/{path}", timeout=300, **kwargs)
    response.raise_for_status()
    return response.json()


def get_entrez_ids(session, symbols):
    genes = call_api(
        session, "POST", "genes/fetch", params={"geneIdType": "HUGO_GENE_SYMBOL"}, json=symbols
    )
    found = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes}
    missing = set(symbols) - set(found)
    if missing:
        log.warning("genes not found on cBioPortal: %s", sorted(missing))
    return found


def get_mutation_profiles(session):
    profiles = call_api(session, "GET", "molecular-profiles", params={"projection": "SUMMARY"})
    return {
        p["studyId"]: p["molecularProfileId"]
        for p in profiles
        if p["molecularAlterationType"] == "MUTATION_EXTENDED"
        and p["molecularProfileId"].endswith("_mutations")
    }  # somatic mutation profiles only


def get_mutations(session, profile_id, entrez_ids):
    # returns mutations in a profile for given list of genes
    body = {"molecularProfileIds": [profile_id], "entrezGeneIds": entrez_ids}
    data = call_api(
        session, "POST", "mutations/fetch", params={"projection": "DETAILED"}, json=body
    )
    df = pd.DataFrame(data)
    if not df.empty:
        df["hugoGeneSymbol"] = df["gene"].str.get("hugoGeneSymbol")
        df = df.drop(columns=["gene", "uniqueSampleKey", "uniquePatientKey"])
    return df


def get_samples(session, study_id):
    # returns every sample in a study
    data = call_api(session, "GET", f"studies/{study_id}/samples", params={"projection": "SUMMARY"})
    return pd.DataFrame(data).drop(columns=["uniqueSampleKey", "uniquePatientKey"])


def main():
    setup_logging()
    genes = read_list(CONFIG / "genes.txt")
    studies = read_list(CONFIG / "studies.txt")

    session = requests.Session()
    entrez_ids = list(get_entrez_ids(session, genes).values())
    profiles = get_mutation_profiles(session)

    mutations, samples, failed = [], [], []
    for i, study in enumerate(studies, 1):
        if study not in profiles:
            log.warning("[%d/%d] %s: no mutation profile, skipped", i, len(studies), study)
            continue
        try:
            m = get_mutations(session, profiles[study], entrez_ids)
            s = get_samples(session, study)
        except requests.RequestException:
            log.exception("[%d/%d] %s: request failed", i, len(studies), study)
            failed.append(study)
            continue
        log.info("[%d/%d] %s: %d mutations, %d samples", i, len(studies), study, len(m), len(s))
        if not m.empty:
            mutations.append(m)
        samples.append(s)

    OUT.mkdir(parents=True, exist_ok=True)
    pd.concat(mutations).to_csv(OUT / "mutations.tsv", sep="\t", index=False)
    pd.concat(samples).to_csv(OUT / "samples.tsv", sep="\t", index=False)
    log.info(
        "wrote %d mutations and %d samples to %s",
        sum(map(len, mutations)),
        sum(map(len, samples)),
        OUT,
    )
    if failed:
        log.warning("%d studies failed: %s", len(failed), failed)


if __name__ == "__main__":
    main()
