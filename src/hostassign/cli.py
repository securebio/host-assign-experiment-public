"""hostassign: virus taxid -> NCBI Virus host metadata -> jev host decision -> report."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import sys
from pathlib import Path
from typing import List, Optional, Tuple

from .jev import (API_KEY_ENV, DEFAULT_MODEL, JevClient, build_questions, build_state,
                  load_api_key, parse_response)
from .report import write_html, write_tsv
from .taxonomy import MIN_RANK_CHOICES, resolve
from .vvsearch import TaxidEvidence, VVSearchClient

logger = logging.getLogger("hostassign")


def read_taxids(path: Path) -> List[Tuple[str, Optional[str]]]:
    """Read (taxid, tax_name) from a TSV with a ``taxid`` column (``tax_name`` optional)."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames or "taxid" not in reader.fieldnames:
            raise SystemExit(f"{path}: expected a 'taxid' column")
        return [(r["taxid"].strip(), (r.get("tax_name") or "").strip() or None)
                for r in reader if r["taxid"].strip()]


def filter_by_rank(taxa: List[Tuple[str, Optional[str]]], min_rank: str, cache_file: Path,
                   out: Path) -> List[Tuple[str, Optional[str]]]:
    """Drop taxa above ``min_rank``; fill missing names; follow merged taxids.

    Dropped taxa are written to ``<out>/dropped_taxids.tsv`` with the reason.
    """
    info = resolve([t for t, _ in taxa], cache_file=cache_file)
    kept, dropped, seen = [], [], set()
    for taxid, name in taxa:
        ti = info.get(taxid)
        if ti is None:
            dropped.append((taxid, name or "", "", "not found in NCBI taxonomy"))
            continue
        if ti.current_taxid:
            logger.info("taxid %s was merged into %s", taxid, ti.current_taxid)
        current = ti.current_taxid or taxid
        if not ti.at_or_below(min_rank):
            dropped.append((taxid, ti.name, ti.rank, f"above {min_rank}"))
        elif current in seen:
            dropped.append((taxid, ti.name, ti.rank, f"duplicate of {current}"))
        else:
            seen.add(current)
            kept.append((current, name or ti.name))
    with open(out / "dropped_taxids.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["taxid", "tax_name", "rank", "reason"])
        w.writerows(dropped)
    logger.info("rank filter (%s and below): kept %d, dropped %d (see %s)", min_rank,
                len(kept), len(dropped), out / "dropped_taxids.tsv")
    return kept


def get_evidence(vv: VVSearchClient, cache: Path, taxid: str, name: Optional[str],
                 refresh: bool) -> TaxidEvidence:
    f = cache / "vvsearch" / f"{taxid}.json"
    if f.exists() and not refresh:
        ev = TaxidEvidence.from_dict(json.loads(f.read_text()))
        if name:
            ev.tax_name = name
        return ev
    logger.info("vvsearch2: fetching taxid %s (%s)", taxid, name or "?")
    ev = vv.fetch(taxid, name)
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(ev.to_dict(), indent=1))
    return ev


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser(prog="hostassign", description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--taxids-tsv", type=Path, help="TSV with 'taxid' (and optional 'tax_name') columns")
    src.add_argument("--taxid", nargs="+", help="One or more taxids")
    p.add_argument("--out", type=Path, default=Path("results"), help="Output directory")
    p.add_argument("--cache", type=Path, default=Path("cache"), help="Cache directory")
    p.add_argument("--model", default=DEFAULT_MODEL, help="jev model id (default: %(default)s)")
    p.add_argument("--threshold", type=float, default=0.5,
                   help="Noul probability at which a host group is 'called' (default: %(default)s)")
    p.add_argument("--min-rank", choices=MIN_RANK_CHOICES, default="genus",
                   help="Keep taxa at this rank or below it (default: %(default)s; 'any' disables)")
    p.add_argument("--limit", type=int, help="Only process the first N taxids (after filtering)")
    p.add_argument("--dry-run", action="store_true",
                   help="Fetch evidence and write jev request bodies, but don't call jev")
    p.add_argument("--refresh", action="store_true", help="Ignore cached vvsearch2/jev results")
    p.add_argument("-v", "--verbose", action="store_true")
    args = p.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")

    api_key = None if args.dry_run else load_api_key()
    if not args.dry_run and not api_key:
        raise SystemExit(
            f"No jev API key found. Either `export {API_KEY_ENV}=...` or put "
            f"`{API_KEY_ENV}=...` in a .env file in the directory you run from "
            "(see .env.example). Use --dry-run to inspect requests without a key."
        )

    taxa = read_taxids(args.taxids_tsv) if args.taxids_tsv else [(t, None) for t in args.taxid]
    args.out.mkdir(parents=True, exist_ok=True)
    taxa = filter_by_rank(taxa, args.min_rank, args.cache / "taxonomy.json", args.out)
    if args.limit:
        taxa = taxa[: args.limit]

    jev = JevClient(api_key or "", model=args.model)
    vv = VVSearchClient()
    questions = build_questions()

    rows = []
    for taxid, name in taxa:
        ev = get_evidence(vv, args.cache, taxid, name, args.refresh)
        if ev.n_records == 0:
            logger.warning("skipping taxid %s: no NCBI Virus records", taxid)
            continue
        body = jev.request_body(build_state(ev), questions)
        digest = hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest()[:12]
        if args.dry_run:
            req_dir = args.out / "requests"
            req_dir.mkdir(exist_ok=True)
            (req_dir / f"{taxid}.json").write_text(json.dumps(body, indent=1))
            continue
        cf = args.cache / "jev" / f"{taxid}_{digest}.json"
        if cf.exists() and not args.refresh:
            resp = json.loads(cf.read_text())
        else:
            logger.info("jev: deciding host for %s (%s)", ev.tax_name, taxid)
            resp = jev.system_one(body["state"], body["questions"])
            cf.parent.mkdir(parents=True, exist_ok=True)
            cf.write_text(json.dumps(resp, indent=1))
        call = parse_response(ev, resp)
        rows.append((ev, call))
        logger.info("  -> primary=%s (conf %.2f), human=%.2f, ww_human_source=%.2f",
                    call.primary_host, call.primary_confidence,
                    call.host_probs["human"], call.ww_human_source)

    if args.dry_run:
        logger.info("dry run: wrote request bodies to %s", args.out / "requests")
        return 0
    if not rows:
        logger.error("no results")
        return 1
    write_tsv(args.out / "host_calls.tsv", rows, args.threshold)
    write_html(args.out / "report.html", rows, args.threshold)
    tokens = sum(c.usage.get("input_tokens", 0) for _, c in rows)
    logger.info("wrote %s and %s (%d input tokens)", args.out / "host_calls.tsv",
                args.out / "report.html", tokens)
    return 0


if __name__ == "__main__":
    sys.exit(main())
