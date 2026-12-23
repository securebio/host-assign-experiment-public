"""Write the decisions TSV and a self-contained HTML report."""

from __future__ import annotations

import csv
import html
from datetime import date
from pathlib import Path
from typing import List, Tuple

from .jev import HOST_CATEGORIES, HostCall
from .vvsearch import TaxidEvidence

# Sequential blue ramp (light -> dark), steps 100..700 of the reference palette.
_RAMP = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5",
         "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"]
_SURFACE = "#fcfcfb"

_LABELS = {
    "human": "Human", "nonhuman_primate": "NH primate", "companion_animal": "Pet",
    "livestock": "Livestock", "poultry": "Poultry", "rodent": "Rodent", "bat": "Bat",
    "wild_bird": "Wild bird", "other_mammal": "Other mammal",
    "other_vertebrate": "Fish/reptile/amph.", "invertebrate": "Invertebrate",
    "plant_fungi": "Plant/fungi", "bacteria_archaea": "Bacteria/archaea",
    "unknown": "Unknown / no single host",
}


def _color(p: float) -> Tuple[str, str]:
    """Background and text color for a probability cell."""
    if p < 0.05:
        return _SURFACE, "#6b6b66"
    idx = min(len(_RAMP) - 1, int(p * len(_RAMP)))
    return _RAMP[idx], ("#ffffff" if idx >= 6 else "#1f1f1d")


def write_tsv(path: Path, rows: List[Tuple[TaxidEvidence, HostCall]], threshold: float) -> None:
    cats = list(HOST_CATEGORIES)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["taxid", "tax_name", "n_records", "n_records_with_host",
                    "pct_records_host_human", "primary_host", "primary_confidence",
                    "reservoir_host", "reservoir_confidence",
                    "p_ww_human_source", "p_evidence_sufficient", "hosts_called"]
                   + [f"p_infects_{c}" for c in cats] + ["model"])
        for ev, call in rows:
            annotated = ev.n_records - ev.n_records_without_host
            human = sum(c for h, c in ev.record_hosts if h == "Homo sapiens")
            w.writerow([
                ev.taxid, ev.tax_name, ev.n_records, annotated,
                f"{100 * human / annotated:.1f}" if annotated else "",
                call.primary_host, f"{call.primary_confidence:.3f}",
                call.reservoir_host, f"{call.reservoir_confidence:.3f}",
                f"{call.ww_human_source:.3f}", f"{call.evidence_sufficient:.3f}",
                ",".join(call.hosts_called(threshold)),
            ] + [f"{call.host_probs[c]:.3f}" for c in cats] + [call.model])


def _cell(p: float, tip: str, label_threshold: float) -> str:
    bg, fg = _color(p)
    text = f"{p:.2f}" if p >= label_threshold else ""
    return (f'<td class="hm" style="background:{bg};color:{fg}" '
            f'data-tip="{html.escape(tip)}">{text}</td>')


def _evidence_block(ev: TaxidEvidence, call: HostCall) -> str:
    e = html.escape
    annotated = ev.n_records - ev.n_records_without_host
    top = ev.record_hosts[:12]
    maxc = max((c for _, c in top), default=1)
    bars = "".join(
        f'<div class="bar-row"><span class="bar-label">{e(h)}</span>'
        f'<span class="bar" style="width:{max(2, 240 * c / maxc):.0f}px"></span>'
        f'<span class="bar-val">{c:,} ({100 * c / annotated:.1f}%)</span></div>'
        for h, c in top
    ) or "<p class='muted'>No host-annotated records.</p>"
    prim = sorted(call.primary_probs.items(), key=lambda kv: -kv[1])[:4]
    prim_txt = ", ".join(f"{_LABELS.get(k, k)} {v:.2f}" for k, v in prim)

    def lst(pairs, limit=8):
        return "".join(f"<li>{e(str(x))} <span class='muted'>({c:,})</span></li>"
                       for x, c in pairs[:limit]) or "<li class='muted'>none</li>"

    return f"""
<details id="t{e(ev.taxid)}">
  <summary><b>{e(ev.tax_name)}</b> <span class="muted">taxid {e(ev.taxid)} ·
    {ev.n_records:,} records · {annotated:,} with host</span></summary>
  <div class="ev">
    <p class="muted">{e(' > '.join(ev.lineage[1:]) if ev.lineage else '')}
      {(' · ' + e(ev.genome_type)) if ev.genome_type else ''}
      · NCBI host class: {e(', '.join(h for h, _ in ev.taxonomy_host_class) or 'n/a')}</p>
    <p><b>Circulates in:</b> {e(_LABELS.get(call.primary_host, call.primary_host))}
      (confidence {call.primary_confidence:.2f}) · <b>reservoir:</b>
      {e(_LABELS.get(call.reservoir_host, call.reservoir_host))}
      (confidence {call.reservoir_confidence:.2f})<br>
      <span class="muted">top probabilities for host it circulates in: {e(prim_txt)}</span></p>
    <div class="cols">
      <div><h4>Record hosts (Host_s)</h4>{bars}
        {f"<p class='muted'>+{ev.n_records_other_hosts:,} records from less common hosts</p>" if ev.n_records_other_hosts else ""}
      </div>
      <div><h4>Isolation sources</h4><ul>{lst(ev.isolation_sources)}</ul>
        <h4>Countries</h4><ul>{lst(ev.countries, 6)}</ul></div>
    </div>
    <h4>Common record descriptions</h4><ul>{lst(ev.top_descriptions, 6)}</ul>
    {f"<h4>Descriptions of records without a host</h4><ul>{lst(ev.top_descriptions_no_host, 6)}</ul>" if ev.top_descriptions_no_host else ""}
  </div>
</details>"""


def write_html(path: Path, rows: List[Tuple[TaxidEvidence, HostCall]], threshold: float,
               title: str = "Viral host assignment (jev)") -> None:
    e = html.escape
    cats = list(HOST_CATEGORIES)
    head = "".join(f'<th class="rot"><div><span>{e(_LABELS[c])}</span></div></th>' for c in cats)
    body = []
    for ev, call in rows:
        tips = {c: f"{ev.tax_name} · infects {_LABELS[c]}: P={call.host_probs[c]:.3f}" for c in cats}
        cells = "".join(_cell(call.host_probs[c], tips[c], threshold) for c in cats)
        low_ev = ' <span class="flag" title="jev judged the metadata insufficient">⚠ thin evidence</span>' \
            if call.evidence_sufficient < 0.5 else ""
        body.append(
            f'<tr><td class="name"><a href="#t{e(ev.taxid)}">{e(ev.tax_name)}</a>'
            f'<span class="muted"> {e(ev.taxid)}</span>{low_ev}</td>'
            f'<td class="prim">{e(_LABELS.get(call.primary_host, call.primary_host))}'
            f' <span class="muted">{call.primary_confidence:.2f}</span></td>'
            f'<td class="prim{" zoo" if call.reservoir_host != call.primary_host else ""}">'
            f'{e(_LABELS.get(call.reservoir_host, call.reservoir_host))}'
            f' <span class="muted">{call.reservoir_confidence:.2f}</span></td>'
            + _cell(call.ww_human_source,
                    f"{ev.tax_name} · P(WW detection is from human shedding)={call.ww_human_source:.3f}",
                    threshold)
            + '<td class="gap"></td>' + cells + "</tr>"
        )
    legend = "".join(f'<span class="sw" style="background:{c}"></span>' for c in _RAMP)
    models = sorted({c.model for _, c in rows if c.model})
    details = "".join(_evidence_block(ev, call) for ev, call in rows)

    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>{e(title)}</title>
<style>
:root {{ --surface:{_SURFACE}; --ink:#1f1f1d; --muted:#6b6b66; --rule:#e4e3df; }}
@media (prefers-color-scheme: dark) {{
  :root {{ --surface:#1a1a19; --ink:#ecebe7; --muted:#a3a29c; --rule:#383835; }}
}}
body {{ font-family: system-ui, -apple-system, "Segoe UI", sans-serif; background:var(--surface);
  color:var(--ink); margin:2rem; max-width:1400px; }}
h1 {{ font-size:1.4rem; margin-bottom:.2rem; }} h4 {{ margin:.8rem 0 .3rem; font-size:.85rem; }}
.muted {{ color:var(--muted); font-size:.85em; }}
table {{ border-collapse:separate; border-spacing:2px; }}
td, th {{ font-size:.82rem; }}
td.hm {{ width:44px; height:26px; text-align:center; border-radius:4px; font-variant-numeric:tabular-nums;
  cursor:default; }}
td.hm:hover {{ outline:2px solid var(--ink); }}
td.name {{ padding-right:12px; white-space:nowrap; }} td.name a {{ color:var(--ink); }}
td.prim {{ padding-right:10px; white-space:nowrap; }}
td.zoo {{ font-style:italic; }}  /* reservoir differs from the host it circulates in */
td.gap {{ width:10px; }}
th.rot {{ height:110px; white-space:nowrap; vertical-align:bottom; padding:0; }}
th.rot > div {{ transform-origin: bottom left; transform: translate(24px, -4px) rotate(-50deg);
  width:30px; }}
th.rot span {{ font-weight:500; }}
.flag {{ color:var(--muted); font-size:.75em; margin-left:6px; }}
.sw {{ display:inline-block; width:18px; height:12px; margin-right:2px; border-radius:2px; }}
.legend {{ display:flex; align-items:center; gap:8px; margin:.5rem 0 1rem; font-size:.8rem; }}
#tip {{ position:fixed; pointer-events:none; background:var(--ink); color:var(--surface);
  padding:4px 8px; border-radius:4px; font-size:.8rem; display:none; z-index:10; }}
details {{ border-top:1px solid var(--rule); padding:.5rem 0; }}
summary {{ cursor:pointer; }}
.ev {{ padding:.3rem 0 .5rem 1rem; }}
.cols {{ display:flex; gap:3rem; flex-wrap:wrap; }}
.bar-row {{ display:flex; align-items:center; gap:6px; font-size:.8rem; margin:2px 0; }}
.bar-label {{ width:200px; text-align:right; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }}
.bar {{ height:10px; background:#2a78d6; border-radius:0 4px 4px 0; }}
.bar-val {{ color:var(--muted); font-variant-numeric:tabular-nums; }}
ul {{ margin:.2rem 0; padding-left:1.2rem; font-size:.82rem; }}
</style></head><body>
<h1>{e(title)}</h1>
<p class="muted">Generated {date.today().isoformat()} · model {e(', '.join(models) or 'n/a')} ·
  evidence: NCBI Virus (vvsearch2) record metadata for each taxid and its descendants.
  Cells are jev's independent probability that the virus naturally infects each host group;
  values ≥ {threshold:.2f} are printed. "WW: human source" = P(a wastewater detection comes from human shedding).
  Full numbers are in <code>host_calls.tsv</code>.</p>
<div class="legend"><span>P = 0</span>{legend}<span>P = 1</span></div>
<table>
<thead><tr><th></th><th style="text-align:left;vertical-align:bottom">Circulates in<br><span class="muted">conf.</span></th>
<th style="text-align:left;vertical-align:bottom">Reservoir<br><span class="muted">conf.</span></th>
<th class="rot"><div><span>WW: human source</span></div></th><th></th>{head}</tr></thead>
<tbody>{''.join(body)}</tbody></table>
<h2 style="font-size:1.1rem;margin-top:2rem">Evidence per taxid</h2>
{details}
<div id="tip"></div>
<script>
const tip = document.getElementById('tip');
document.querySelectorAll('td.hm').forEach(td => {{
  td.addEventListener('mousemove', ev => {{
    tip.textContent = td.dataset.tip; tip.style.display = 'block';
    tip.style.left = (ev.clientX + 12) + 'px'; tip.style.top = (ev.clientY + 12) + 'px';
  }});
  td.addEventListener('mouseleave', () => tip.style.display = 'none');
}});
</script>
</body></html>"""
    path.write_text(page)
