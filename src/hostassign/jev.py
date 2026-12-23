"""Turn vvsearch2 evidence into a jev (TypeSafe System One) request and parse the answer.

Decision shape
--------------
* One **noul** per host category: independent P(virus naturally infects this
  host group). Multi-host viruses can score high on several categories.
* Two **choices** over the host categories plus "unknown": the primary host and
  the reservoir that maintains the virus through sustained natural transmission.
* Two triage nouls for wastewater use: is human shedding the most likely source
  of this virus in municipal wastewater, and is the metadata sufficient.

Question instructions are identical across taxids; only the state changes. That
keeps calls comparable and lets jev use its own background knowledge of the
virus alongside the metadata.
"""

from __future__ import annotations

import logging
import os
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import requests

from .vvsearch import TaxidEvidence

logger = logging.getLogger(__name__)

API_URL = "https://api.typesafe.ai/v1/systemone"
DEFAULT_MODEL = "jev-latest"
API_KEY_ENV = "TYPESAFE_API_KEY"

# Ordered for display; "human" first because WW triage is the main use case.
HOST_CATEGORIES: Dict[str, str] = {
    "human": "Humans (Homo sapiens).",
    "nonhuman_primate": "Non-human primates: monkeys, apes, lemurs.",
    "companion_animal": "Pets: dogs, cats, ferrets, pet rabbits, other household pets.",
    "livestock": "Farmed mammals: pigs, cattle, sheep, goats, horses, camels, farmed rabbits.",
    "poultry": "Domestic birds: chickens, turkeys, ducks, geese, quail, pigeons kept by people.",
    "rodent": "Rodents: mice, rats, voles, squirrels, other rodents.",
    "bat": "Bats (Chiroptera).",
    "wild_bird": "Wild birds.",
    "other_mammal": "Other mammals not listed above: wild carnivores, deer, shrews, marine mammals, etc.",
    "other_vertebrate": "Fish, reptiles, amphibians.",
    "invertebrate": "Insects, ticks, crustaceans, mollusks (incl. shellfish), other invertebrates.",
    "plant_fungi": "Plants (incl. food crops), algae, fungi.",
    "bacteria_archaea": "Bacteria or archaea (i.e. the virus is a phage/prokaryotic virus).",
}

_INTERPRETATION_GUIDANCE = [
    "The state summarises NCBI Virus (GenBank) sequence metadata for this virus taxon "
    "and all of its descendant taxa.",
    "record_host_annotations counts sequence records by the host they were sampled from. "
    "Sampling is heavily biased toward human clinical samples and toward well-studied "
    "animals, so use counts as evidence, not as prevalence.",
    "A host annotation can reflect a contaminant, dietary passenger, or environmental "
    "sample rather than true infection (e.g. plant viruses in human stool, any virus in "
    "sewage). Do not count those as infection.",
    "Record descriptions sometimes name the host (e.g. 'porcine', 'bat', 'canine') "
    "when the host field is empty.",
    "You may use your own knowledge of this virus taxon in addition to the metadata.",
]


def build_state(ev: TaxidEvidence, max_hosts: int = 25) -> Dict:
    annotated = ev.n_records - ev.n_records_without_host
    hosts = [
        {"host": h, "records": c, "percent_of_host_annotated":
            round(100 * c / annotated, 1) if annotated else None}
        for h, c in ev.record_hosts[:max_hosts]
    ]
    state = {
        "virus_taxon": {
            "name": ev.tax_name,
            "ncbi_taxid": ev.taxid,
            "lineage": " > ".join(ev.lineage) if ev.lineage else None,
            "genome_type": ev.genome_type,
        },
        "sequence_records": {
            "total": ev.n_records,
            "with_host_annotation": annotated,
            "without_host_annotation": ev.n_records_without_host,
        },
        "ncbi_taxonomy_host_class": [h for h, _ in ev.taxonomy_host_class],
        "record_host_annotations": hosts,
        "isolation_sources": [{"source": s, "records": c} for s, c in ev.isolation_sources],
        "countries": [{"country": s, "records": c} for s, c in ev.countries],
        "common_record_descriptions": [d for d, _ in ev.top_descriptions],
        "common_descriptions_of_records_without_host": [
            d for d, _ in ev.top_descriptions_no_host
        ],
    }
    remaining = len(ev.record_hosts) - max_hosts
    if remaining > 0 or ev.n_records_other_hosts:
        state["sequence_records"]["records_from_less_common_hosts_not_listed"] = (
            ev.n_records_other_hosts
            + sum(c for _, c in ev.record_hosts[max_hosts:])
        )
    return state


def build_questions() -> Dict[str, Dict]:
    q: Dict[str, Dict] = {}
    for cat, desc in HOST_CATEGORIES.items():
        q[f"infects_{cat}"] = {
            "type": "noul",
            "instructions": {
                "question": f"Does this virus taxon naturally infect and replicate in this "
                            f"host group: {desc}",
                "guidance": _INTERPRETATION_GUIDANCE,
            },
            "criteria": {
                "true": "Members of this host group are genuine natural hosts (infection "
                        "and replication), including occasional spillover hosts.",
                "false": "This host group is not infected, or only appears as a "
                         "contaminant, dietary passenger, or environmental sample.",
            },
        }
    # Keep current circulation separate from reservoir maintenance. Neither
    # choice should force an assignment from evolutionary origin or weak data.
    q["primary_host"] = {
        "type": "choice",
        "instructions": {
            "question": "Which single host group, if any, can be defensibly identified "
                        "as the primary host in which this virus taxon circulates today?",
            "note": "Answer about the host the virus circulates in now, NOT where it "
                    "evolutionarily came from. If the virus originated in an animal "
                    "reservoir but now sustains transmission in another host group, "
                    "answer with the host group it circulates in today. Choose unknown "
                    "when the evidence is insufficient, no listed group fits, or the "
                    "taxon spans multiple host groups without a defensible single "
                    "primary host. Sequence-record counts alone do not establish a "
                    "primary host.",
            "guidance": _INTERPRETATION_GUIDANCE,
        },
        "criteria": {
            **HOST_CATEGORIES,
            "unknown": "Unknown or no defensible primary host: insufficient evidence, "
                       "no listed host group fits, or multiple host groups with no "
                       "defensible single primary.",
        },
    }
    q["reservoir_host"] = {
        "type": "choice",
        "instructions": {
            "question": "Which single host group, if any, has an established role as "
                        "the natural reservoir maintaining this virus taxon through "
                        "sustained natural transmission?",
            "note": "A reservoir maintains the virus through ongoing natural "
                    "transmission; evolutionary origin alone does not establish this "
                    "role. Use evidence about this taxon and its descendants, not "
                    "hosts of related viruses. Occasional spillover, experimental "
                    "infection, and passive detection do not establish a reservoir. "
                    "Humans may be the reservoir when they sustain natural "
                    "transmission. Choose unknown when reservoir maintenance is "
                    "unestablished, no listed group fits, or multiple host groups "
                    "maintain the virus without a defensible single reservoir group.",
            "guidance": _INTERPRETATION_GUIDANCE,
        },
        "criteria": {
            **HOST_CATEGORIES,
            "unknown": "Unknown or no defensible single reservoir: natural "
                       "maintenance is unestablished, no listed host group fits, or "
                       "multiple groups maintain the virus without a defensible "
                       "single reservoir group.",
        },
    }
    q["ww_human_source"] = {
        "type": "noul",
        "instructions": {
            "question": "If this virus is detected in municipal wastewater, is shedding "
                        "from infected humans the most likely source (rather than animals, "
                        "food, or the environment)?",
            "guidance": _INTERPRETATION_GUIDANCE,
        },
        "criteria": {
            "true": "Wastewater detections most likely come from infected people.",
            "false": "Wastewater detections most likely come from animal, dietary, "
                     "or environmental sources.",
        },
    }
    q["evidence_sufficient"] = {
        "type": "noul",
        "instructions": "The sequence metadata in the state contains enough host "
                        "information to determine this virus's hosts confidently.",
    }
    return q


@dataclass
class HostCall:
    taxid: str
    tax_name: str
    host_probs: Dict[str, float]
    primary_host: str
    primary_probs: Dict[str, float]
    primary_confidence: float
    reservoir_host: str
    reservoir_confidence: float
    ww_human_source: float
    evidence_sufficient: float
    model: str = ""
    usage: Dict = field(default_factory=dict)

    def hosts_called(self, threshold: float = 0.5) -> List[str]:
        return [c for c in HOST_CATEGORIES if self.host_probs.get(c, 0.0) >= threshold]

    def to_dict(self) -> Dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: Dict) -> "HostCall":
        return cls(**d)


def parse_response(ev: TaxidEvidence, resp: Dict) -> HostCall:
    a = resp["answers"]
    primary = a["primary_host"]
    reservoir = a["reservoir_host"]
    return HostCall(
        taxid=ev.taxid,
        tax_name=ev.tax_name,
        host_probs={c: float(a[f"infects_{c}"]["noul"]) for c in HOST_CATEGORIES},
        primary_host=primary["choice"],
        primary_probs={k: float(v) for k, v in primary["probabilities"].items()},
        primary_confidence=float(primary["confidence"]),
        reservoir_host=reservoir["choice"],
        reservoir_confidence=float(reservoir["confidence"]),
        ww_human_source=float(a["ww_human_source"]["noul"]),
        evidence_sufficient=float(a["evidence_sufficient"]["noul"]),
        model=resp.get("model", ""),
        usage=resp.get("usage", {}),
    )


def load_api_key(env_file: Optional[Path] = None) -> Optional[str]:
    """Return the key from the environment, else from a ``.env`` file."""
    key = os.environ.get(API_KEY_ENV)
    if key:
        return key.strip()
    env_file = env_file or Path.cwd() / ".env"
    if env_file.is_file():
        for line in env_file.read_text().splitlines():
            line = line.strip()
            if line.startswith("export "):
                line = line[len("export "):]
            name, sep, value = line.partition("=")
            if sep and name.strip() == API_KEY_ENV:
                value = value.strip().strip("'\"")
                return value or None
    return None


class JevClient:
    RETRY_STATUS = {429, 500, 502, 503, 504, 529}

    def __init__(self, api_key: str, model: str = DEFAULT_MODEL,
                 timeout: float = 60.0, max_attempts: int = 5):
        self.model = model
        self.timeout = timeout
        self.max_attempts = max_attempts
        self.session = requests.Session()
        self.session.headers.update({
            "Authorization": f"Bearer {api_key}",
            "Content-Type": "application/json",
        })

    def request_body(self, state: Dict, questions: Dict) -> Dict:
        return {"model": self.model, "state": state, "questions": questions}

    def system_one(self, state: Dict, questions: Dict) -> Dict:
        body = self.request_body(state, questions)
        delay = 1.0
        for attempt in range(1, self.max_attempts + 1):
            r = self.session.post(API_URL, json=body, timeout=self.timeout)
            if r.status_code == 200:
                return r.json()
            if r.status_code in self.RETRY_STATUS and attempt < self.max_attempts:
                logger.warning("jev HTTP %d (attempt %d); retrying in %.0fs",
                               r.status_code, attempt, delay)
                time.sleep(delay)
                delay *= 2
                continue
            raise RuntimeError(f"jev request failed: HTTP {r.status_code}: {r.text[:500]}")
        raise AssertionError("unreachable")
