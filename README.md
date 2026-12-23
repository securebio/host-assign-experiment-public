# host-assign-experiment

This tool is experimental. Live host predictions require a TypeSafe AI/Jev account and API key.

Predict the host(s) of a virus taxid with **jev** (TypeSafe's System One decision model),
using NCBI Virus record metadata as evidence.

```
taxid ──vvsearch2 facets──▶ evidence (record hosts, isolation sources, countries, descriptions)
      ──JSON state + typed questions──▶ jev ──▶ host_calls.tsv + report.html
```

## Setup

```bash
uv sync
cp .env.example .env      # then put your key in .env:  TYPESAFE_API_KEY=...
```

The key is read from the `TYPESAFE_API_KEY` environment variable first, then from `.env`
in the directory you run from. `.env` is gitignored.

## Run

```bash
uv run hostassign --taxid 2697049 --out results/example
```

To run a batch, supply a TSV with a `taxid` column. The optional `tax_name` column
overrides the name resolved from NCBI taxonomy.

```bash
mkdir -p results
printf 'taxid\n2697049\n' > results/example-taxids.tsv
uv run hostassign --taxids-tsv results/example-taxids.tsv --out results/batch
```

To inspect the Jev requests without an API key, use `--dry-run`. This still fetches
NCBI evidence and writes the request bodies under the output directory.

```bash
uv run hostassign --taxid 2697049 --dry-run --out results/dry-run
```

**Rank filter (`--min-rank`, default `genus`).** Each taxid is resolved via NCBI E-utilities
(cached in `cache/taxonomy.json`). A taxon is kept when its own rank is at or finer than the min
rank. Unranked taxa ("no rank", "clade") have no level to compare, so they are kept only when a
ranked ancestor sits at or below it — that keeps Norovirus GII (clade, under genus *Norovirus*)
and drops bins like "unclassified Astroviridae". High-level taxa (Viruses, Riboviria,
*Picornaviridae*, subfamilies) are dropped.

Don't substitute an ancestry-only test here: NCBI files many species under an unclassified bin
with no genus at all (Astrovirus MLB2 hangs directly off "unclassified Astroviridae"), and an
ancestor test silently drops them.

Merged taxids are followed to their current id. Everything dropped is listed with a reason in
`<out>/dropped_taxids.tsv` — worth a skim, since it's where a filter bug would show up. Use
`--min-rank any` to disable. Results are cached in `cache/`:
vvsearch2 evidence per taxid, and jev responses keyed by a hash of the request, so changing
the questions or evidence triggers a new call. Use `--refresh` to bypass the cache.

## What jev is asked

The **state** is one JSON object per taxid: name, lineage, and genome type; record counts;
NCBI's taxonomy-level host class; record-level `Host_s` counts with percentages; isolation
sources; countries; the most common record descriptions; and the most common descriptions
among records *without* a host annotation. Records cover the taxid and all of its
descendants. Patent records are excluded.

The **questions** are the same for every taxid (`src/hostassign/jev.py`):

| question | type | meaning |
|---|---|---|
| `infects_<category>` ×13 | noul | P(virus naturally infects and replicates in this host group). Independent, so a virus can have several hosts. |
| `primary_host` | choice | A defensible single primary host for **current circulation**, or `unknown`. |
| `reservoir_host` | choice | A defensible single reservoir that maintains the taxon through **sustained natural transmission**, or `unknown`. |
| `ww_human_source` | noul | P(a wastewater detection comes from human shedding). |
| `evidence_sufficient` | noul | Whether the metadata alone is enough. Shown as "⚠ thin evidence" in the report when < 0.5. |

The primary host and reservoir are evaluated separately. A reservoir maintains the
taxon through ongoing natural transmission. Hosts of related viruses, occasional
spillover, experimental infection, and passive detection are insufficient evidence
for a reservoir. Humans can be a reservoir.

The 13 categories are human, nonhuman_primate, companion_animal, livestock, poultry, rodent,
bat, wild_bird, other_mammal, other_vertebrate, invertebrate, plant_fungi, and
bacteria_archaea.

As of v0.1.1, both choices also accept `unknown` for insufficient evidence, a host
outside the listed groups, or multiple host groups with no defensible single
assignment. In reports this appears as "Unknown / no single host". It is an
abstention option, not a biological host category: the 13 infection nouls and
`hosts_called` remain separate from it. Changing these questions automatically
changes the request cache key; existing saved reports retain their original calls.

The instructions tell jev that host annotations are sampling-biased, and that diet or
environmental hits (plant viruses in stool, sewage samples) are not infection. They also
allow jev to use its own knowledge of the virus.

## Outputs

- `host_calls.tsv`: one row per taxid, with all probabilities, `hosts_called`
  (nouls ≥ `--threshold`, default 0.5), and % of host-annotated records from humans.
- `report.html`: a heatmap of taxid × host category and a WW human-source column, plus
  expandable per-taxid evidence.

## Caveats

- vvsearch2 is NCBI Virus's internal Solr backend: it's unversioned and has no stability
  contract. Its field names were checked in Nov 2026.
- `ViralHost_ss` is NCBI's coarse *taxonomy-level* host class. `Host_s` is the
  per-record host.
- Higher-rank taxids (e.g. genus *Mamastrovirus*) pool all of their descendants, so the
  host mix is broad.
- **A single `primary_host` choice is lossy for broad taxa.** *Influenza A virus* spans
  avian/swine/human strains, and *Cardiovirus* includes rodent EMCV and human Saffold
  virus. Jev can now choose `unknown` when no single primary is defensible. Read the
  per-category nouls for the host range even when a primary or reservoir is unknown;
  low choice confidence alone does not establish that a taxon has no single host.
- Some unnamed or unclassified taxa can pass the rank filter. Check the report's
  evidence flag when interpreting their predictions.
