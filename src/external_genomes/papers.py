"""Fill a catalog row's paper DOI and title from its PubMed ID (Europe PMC) or its DOI (Crossref)."""
import urllib.error
from urllib.parse import quote

from .catalog import plain

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=lite&query="
CROSSREF = "https://api.crossref.org/works/"


def by_pmid(client, pmid):
    """(doi, title) for a PubMed ID, from Europe PMC; empty strings when it is not found."""
    answer = client.get_json(EUROPE_PMC + quote(f"EXT_ID:{pmid} AND SRC:MED"), allow_missing=True) or {}
    hits = (answer.get("resultList") or {}).get("result") or []
    if not hits:
        return "", ""
    return (hits[0].get("doi") or "").lower(), plain(hits[0].get("title") or "").rstrip(".")


def by_doi(client, doi):
    """The title Crossref gives for a DOI, or ''."""
    try:
        answer = client.get_json(CROSSREF + quote(doi, safe="/"), allow_missing=True) or {}
    except urllib.error.HTTPError as error:
        if error.code != 400:                     # 400: not a well-formed DOI
            raise
        return ""
    titles = (answer.get("message") or {}).get("title") or []
    return plain(titles[0]) if titles else ""


def fill(rows, client, progress=None):
    """Add doi (from pmid) and paper_title to each row that names a paper. Existing values are kept."""
    todo = [r for r in rows if r.get("pmid") or r.get("doi")]
    failed = 0
    for i, row in enumerate(todo, 1):
        try:
            pmid = (row.get("pmid") or "").split(";")[0]
            if pmid and not (row.get("doi") and row.get("paper_title")):
                doi, title = by_pmid(client, pmid)
                row["doi"] = row.get("doi") or doi
                row["paper_title"] = row.get("paper_title") or title
            doi = (row.get("doi") or "").split(";")[0]
            if doi and not row.get("paper_title"):
                row["paper_title"] = by_doi(client, doi)
        except (urllib.error.URLError, OSError) as error:   # one unanswered lookup leaves the title blank; a rerun retries
            failed += 1
            if progress:
                progress(f"papers: {row.get('catalog_id')}: {error}")
        if progress and i % 200 == 0:
            progress(f"papers {i}/{len(todo)}")
    if progress and failed:
        progress(f"papers: {failed} lookups failed; rerun to retry them")
    return rows
