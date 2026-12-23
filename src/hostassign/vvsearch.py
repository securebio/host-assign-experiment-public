"""Pull per-taxid host evidence from NCBI Virus (vvsearch2 Solr backend).

Rather than paging through every record (Rotavirus A has >130k), we use Solr
faceting: one request returns counts of record-level hosts (``Host_s``),
isolation sources, countries, and the most common record descriptions
(``Definition_s``) for the taxid *and all its descendants*
(``VirusLineageId_ss``). A second request pulls the most common descriptions
among records that lack a host annotation, since those sometimes name the host
in free text ("bat astrovirus ...", "porcine ...").

vvsearch2 is an unversioned internal endpoint with no stability contract; field
names here were verified against live responses in 2026-11.
"""

from __future__ import annotations

import logging
import time
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional, Tuple

import requests

from . import __version__

logger = logging.getLogger(__name__)

VVSEARCH_URL = "https://www.ncbi.nlm.nih.gov/genomes/VirusVariation/vvsearch2/"
# Nucleotide records only, excluding patent sequences (Division PAT), whose
# descriptions are patent titles and carry no host information.
_NUCLEOTIDE_FQ = 'SeqType_s:("Nucleotide") AND -Division_s:PAT'
_MIN_INTERVAL = 0.34  # NCBI asks for <= 3 requests/second.


@dataclass
class TaxidEvidence:
    """Everything we know about a taxid's hosts from NCBI Virus metadata."""

    taxid: str
    tax_name: str
    lineage: List[str] = field(default_factory=list)  # root -> taxid names
    genome_type: Optional[str] = None
    n_records: int = 0
    n_records_without_host: int = 0
    # NCBI's taxonomy-level host class for the virus (e.g. "vertebrates").
    taxonomy_host_class: List[Tuple[str, int]] = field(default_factory=list)
    record_hosts: List[Tuple[str, int]] = field(default_factory=list)
    n_records_other_hosts: int = 0  # hosts beyond the facet limit
    isolation_sources: List[Tuple[str, int]] = field(default_factory=list)
    countries: List[Tuple[str, int]] = field(default_factory=list)
    top_descriptions: List[Tuple[str, int]] = field(default_factory=list)
    top_descriptions_no_host: List[Tuple[str, int]] = field(default_factory=list)

    def to_dict(self) -> Dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: Dict) -> "TaxidEvidence":
        d = dict(d)
        for key in (
            "taxonomy_host_class",
            "record_hosts",
            "isolation_sources",
            "countries",
            "top_descriptions",
            "top_descriptions_no_host",
        ):
            d[key] = [tuple(x) for x in d.get(key, [])]
        return cls(**d)


def _pairs(flat: List) -> Tuple[List[Tuple[str, int]], int]:
    """Convert a Solr flat facet list to (pairs, missing_count).

    ``facet.missing=true`` appends ``null, <count>`` to the list.
    """
    pairs, missing = [], 0
    for value, count in zip(flat[::2], flat[1::2]):
        if value is None:
            missing = int(count)
        elif count:
            pairs.append((str(value), int(count)))
    return pairs, missing


class VVSearchClient:
    def __init__(self, timeout: float = 60.0, max_attempts: int = 3):
        self.timeout = timeout
        self.max_attempts = max_attempts
        self._last = 0.0
        self.session = requests.Session()
        self.session.headers["User-Agent"] = f"hostassign/{__version__}"

    def _get(self, params: Dict) -> Dict:
        params = {"wt": "json", "q": "*:*", **params}
        delay = 2.0
        for attempt in range(1, self.max_attempts + 1):
            wait = _MIN_INTERVAL - (time.monotonic() - self._last)
            if wait > 0:
                time.sleep(wait)
            self._last = time.monotonic()
            try:
                r = self.session.get(VVSEARCH_URL, params=params, timeout=self.timeout)
                r.raise_for_status()
                return r.json()
            except (requests.RequestException, ValueError) as exc:
                if attempt == self.max_attempts:
                    raise
                logger.warning("vvsearch2 attempt %d failed (%s); retrying", attempt, exc)
                time.sleep(delay)
                delay *= 2
        raise AssertionError("unreachable")

    def fetch(self, taxid: str, tax_name: Optional[str] = None,
              host_limit: int = 40, desc_limit: int = 12) -> TaxidEvidence:
        taxid = str(taxid)
        lineage_fq = f"VirusLineageId_ss:({taxid})"

        main = self._get({
            "fq": [lineage_fq, _NUCLEOTIDE_FQ],
            "rows": 1,
            "fl": "VirusLineage_ss,VirusLineageId_ss,GenomicMoltype_s",
            "facet": "true",
            "facet.mincount": 1,
            "facet.field": ["Host_s", "ViralHost_ss", "Isolation_csv",
                            "Country_s", "Definition_s"],
            "f.Host_s.facet.limit": host_limit,
            "f.Host_s.facet.missing": "true",
            "f.ViralHost_ss.facet.limit": 10,
            "f.Isolation_csv.facet.limit": 12,
            "f.Country_s.facet.limit": 12,
            "f.Definition_s.facet.limit": desc_limit,
        })
        n = int(main["response"]["numFound"])
        ev = TaxidEvidence(taxid=taxid, tax_name=tax_name or taxid, n_records=n)
        if n == 0:
            logger.warning("taxid %s: no nucleotide records in NCBI Virus", taxid)
            return ev

        doc = main["response"]["docs"][0]
        ev.genome_type = doc.get("GenomicMoltype_s")
        ids = doc.get("VirusLineageId_ss", [])
        names = [entry.split(",")[0].strip() for entry in doc.get("VirusLineage_ss", [])]
        if taxid in ids:
            ev.lineage = names[: ids.index(taxid) + 1]
            if not tax_name:
                ev.tax_name = ev.lineage[-1]

        ff = main["facet_counts"]["facet_fields"]
        ev.record_hosts, ev.n_records_without_host = _pairs(ff["Host_s"])
        ev.n_records_other_hosts = max(
            0, n - ev.n_records_without_host - sum(c for _, c in ev.record_hosts)
        )
        ev.taxonomy_host_class, _ = _pairs(ff["ViralHost_ss"])
        ev.isolation_sources, _ = _pairs(ff["Isolation_csv"])
        ev.countries, _ = _pairs(ff["Country_s"])
        ev.top_descriptions, _ = _pairs(ff["Definition_s"])

        if ev.n_records_without_host:
            nohost = self._get({
                "fq": [lineage_fq, _NUCLEOTIDE_FQ, "-Host_s:[* TO *]"],
                "rows": 0,
                "facet": "true",
                "facet.mincount": 1,
                "facet.field": "Definition_s",
                "f.Definition_s.facet.limit": desc_limit,
            })
            ev.top_descriptions_no_host, _ = _pairs(
                nohost["facet_counts"]["facet_fields"]["Definition_s"]
            )
        return ev
