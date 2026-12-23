"""Resolve taxid names/ranks via NCBI E-utilities and filter by rank.

The rank filter compares *rank order*, not ancestry. A taxon is kept when its own
rank is at or finer than the minimum rank. Many viral taxa are unranked ("no
rank", "clade"), which has no position in the ordering; those are kept only when
some ancestor sits at or below the minimum rank.

Ancestry alone is not enough: NCBI files plenty of species under an unclassified
bin with no genus at all (Astrovirus MLB2 sits directly under "unclassified
Astroviridae"), so an ancestor test would wrongly drop a species. Rank alone is
not enough either, since it would drop unranked taxa like Norovirus GII that do
sit under a genus.
"""

from __future__ import annotations

import json
import logging
import time
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional

import requests

from . import __version__

logger = logging.getLogger(__name__)

EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
_MIN_INTERVAL = 0.34  # NCBI: <= 3 requests/second without an API key.
MIN_RANK_CHOICES = ("genus", "species", "family", "any")

# NCBI ranks coarse -> fine. Only the relative order matters. "no rank" and
# "clade" are deliberately absent: they carry no level and are resolved by
# looking at ancestors instead.
_RANK_ORDER = (
    "acellular root", "superkingdom", "domain", "realm", "subrealm",
    "kingdom", "subkingdom", "phylum", "subphylum", "class", "subclass",
    "superorder", "order", "suborder", "infraorder", "superfamily", "family",
    "subfamily", "tribe", "subtribe", "genus", "subgenus", "species group",
    "species subgroup", "species", "subspecies", "forma specialis", "varietas",
    "strain", "serogroup", "serotype", "biotype", "genotype", "isolate",
)
_RANK_INDEX = {r: i for i, r in enumerate(_RANK_ORDER)}


@dataclass
class TaxonInfo:
    taxid: str
    name: str
    rank: str
    lineage_ranks: List[str] = field(default_factory=list)  # ancestors, root first
    current_taxid: Optional[str] = None  # set when the input taxid was merged

    def at_or_below(self, rank: str) -> bool:
        """True if this taxon sits at ``rank`` or finer."""
        if rank == "any":
            return True
        target = _RANK_INDEX[rank]
        own = _RANK_INDEX.get(self.rank)
        if own is not None:
            return own >= target
        # Unranked ("no rank"/"clade"): defer to the finest ranked ancestor, so
        # Norovirus GII (clade, under genus Norovirus) is kept but the bin
        # "unclassified Astroviridae" (no rank, under a family) is not.
        return any(_RANK_INDEX.get(r, -1) >= target for r in self.lineage_ranks)


def parse_efetch(xml_text: str) -> Dict[str, TaxonInfo]:
    """Parse efetch taxonomy XML into ``{taxid: TaxonInfo}`` (incl. merged aliases)."""
    out: Dict[str, TaxonInfo] = {}
    for tx in ET.fromstring(xml_text).findall("Taxon"):
        tid = tx.findtext("TaxId")
        info = TaxonInfo(
            taxid=tid,
            name=tx.findtext("ScientificName") or tid,
            rank=tx.findtext("Rank") or "",
            lineage_ranks=[a.findtext("Rank") or "" for a in tx.findall("LineageEx/Taxon")],
        )
        out[tid] = info
        for aka in tx.findall("AkaTaxIds/TaxId"):
            out[aka.text] = TaxonInfo(**{**asdict(info), "taxid": aka.text, "current_taxid": tid})
    return out


def resolve(taxids: Iterable[str], cache_file: Optional[Path] = None,
            batch_size: int = 200) -> Dict[str, TaxonInfo]:
    """Return TaxonInfo for each taxid NCBI knows; unknown taxids are omitted."""
    cache: Dict[str, Dict] = {}
    if cache_file and cache_file.exists():
        cache = json.loads(cache_file.read_text())
    wanted = [str(t) for t in dict.fromkeys(taxids)]
    missing = [t for t in wanted if t not in cache]
    session = requests.Session()
    session.headers["User-Agent"] = f"hostassign/{__version__}"
    last = 0.0
    for i in range(0, len(missing), batch_size):
        batch = missing[i : i + batch_size]
        wait = _MIN_INTERVAL - (time.monotonic() - last)
        if wait > 0:
            time.sleep(wait)
        last = time.monotonic()
        logger.info("NCBI taxonomy: resolving %d taxids (%d/%d)", len(batch),
                    i + len(batch), len(missing))
        r = session.post(EFETCH_URL, data={"db": "taxonomy", "id": ",".join(batch),
                                           "tool": "hostassign"}, timeout=60)
        r.raise_for_status()
        for tid, info in parse_efetch(r.text).items():
            cache[tid] = asdict(info)
    if cache_file and missing:
        cache_file.parent.mkdir(parents=True, exist_ok=True)
        cache_file.write_text(json.dumps(cache))
    return {t: TaxonInfo(**cache[t]) for t in wanted if t in cache}
