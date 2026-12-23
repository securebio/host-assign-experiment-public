import csv
import json

import pytest

from hostassign import cli, jev, report
from hostassign.jev import HOST_CATEGORIES, build_questions, build_state, load_api_key, parse_response
from hostassign.taxonomy import TaxonInfo, parse_efetch
from hostassign.vvsearch import TaxidEvidence, _pairs


def make_ev(**kw):
    base = dict(
        taxid="1157338", tax_name="Canine astrovirus",
        lineage=["Viruses", "Astroviridae", "Mamastrovirus", "Canine astrovirus"],
        genome_type="ssRNA(+)", n_records=329, n_records_without_host=12,
        taxonomy_host_class=[("vertebrates", 329)],
        record_hosts=[("Canis lupus familiaris", 313), ("Canis lupus", 3), ("Nyctereutes procyonoides", 1)],
        isolation_sources=[("feces", 249)], countries=[("China", 100)],
        top_descriptions=[("Canine astrovirus strain X ORF2, partial cds", 3)],
        top_descriptions_no_host=[("Canine astrovirus isolate Y, complete genome", 1)],
    )
    base.update(kw)
    return TaxidEvidence(**base)


def fake_response(primary="companion_animal", human=0.1, reservoir=None):
    answers = {f"infects_{c}": {"type": "noul", "noul": 0.02} for c in HOST_CATEGORIES}
    answers["infects_companion_animal"]["noul"] = 0.97
    answers["infects_human"]["noul"] = human
    choices = [*HOST_CATEGORIES, "unknown"]
    probs = {c: 0.01 for c in choices}
    probs[primary] = 1 - 0.01 * (len(choices) - 1)
    reservoir = reservoir or primary
    reservoir_probs = {c: 0.01 for c in choices}
    reservoir_probs[reservoir] = 1 - 0.01 * (len(choices) - 1)
    answers["primary_host"] = {"type": "choice", "choice": primary,
                               "probabilities": probs, "confidence": 0.9}
    answers["reservoir_host"] = {"type": "choice", "choice": reservoir,
                                 "probabilities": reservoir_probs, "confidence": 0.8}
    answers["ww_human_source"] = {"type": "noul", "noul": 0.05}
    answers["evidence_sufficient"] = {"type": "noul", "noul": 0.8}
    return {"model": "jev-1.14.0", "answers": answers,
            "usage": {"input_tokens": 1000, "output_tokens": 10}}


def test_pairs_splits_missing_bucket():
    pairs, missing = _pairs(["Homo sapiens", 10, "Sus scrofa", 2, None, 5])
    assert pairs == [("Homo sapiens", 10), ("Sus scrofa", 2)]
    assert missing == 5


def test_evidence_roundtrip_restores_tuples():
    ev = make_ev()
    again = TaxidEvidence.from_dict(json.loads(json.dumps(ev.to_dict())))
    assert again == ev


def test_build_state_percentages_use_host_annotated_denominator():
    state = build_state(make_ev())
    assert state["sequence_records"]["with_host_annotation"] == 317
    top = state["record_host_annotations"][0]
    assert top["host"] == "Canis lupus familiaris"
    assert top["percent_of_host_annotated"] == pytest.approx(98.7)
    assert state["virus_taxon"]["lineage"].endswith("Canine astrovirus")


def test_build_state_reports_hosts_beyond_listed():
    ev = make_ev(record_hosts=[(f"h{i}", 1) for i in range(30)], n_records_other_hosts=4)
    state = build_state(ev, max_hosts=25)
    assert len(state["record_host_annotations"]) == 25
    assert state["sequence_records"]["records_from_less_common_hosts_not_listed"] == 9


def test_questions_cover_every_category_and_choice_matches():
    q = build_questions()
    for c in HOST_CATEGORIES:
        assert q[f"infects_{c}"]["type"] == "noul"
    assert set(q["primary_host"]["criteria"]) == set(HOST_CATEGORIES) | {"unknown"}
    assert set(q["reservoir_host"]["criteria"]) == set(HOST_CATEGORIES) | {"unknown"}
    assert "unknown" not in HOST_CATEGORIES
    assert "infects_unknown" not in q


def test_reservoir_question_targets_maintenance_not_origin():
    instructions = build_questions()["reservoir_host"]["instructions"]
    question = instructions["question"].lower()
    assert "sustained natural transmission" in question
    assert "origin" not in question
    assert "related viruses" in instructions["note"].lower()


@pytest.mark.parametrize("primary,reservoir", [
    ("unknown", "unknown"), ("unknown", "human"), ("human", "unknown"),
])
def test_unknown_choices_survive_parsing_and_reports(tmp_path, primary, reservoir):
    ev = make_ev()
    call = parse_response(ev, fake_response(primary=primary, reservoir=reservoir))
    assert (call.primary_host, call.reservoir_host) == (primary, reservoir)
    assert "unknown" not in call.host_probs
    assert call.hosts_called() == ["companion_animal"]
    report.write_tsv(tmp_path / "calls.tsv", [(ev, call)], 0.5)
    with (tmp_path / "calls.tsv").open() as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert (row["primary_host"], row["reservoir_host"]) == (primary, reservoir)
    assert "p_infects_unknown" not in row
    report.write_html(tmp_path / "report.html", [(ev, call)], 0.5)
    html = (tmp_path / "report.html").read_text()
    assert "Unknown / no single host" in html
    assert "infects Unknown" not in html


def test_current_host_and_reservoir_are_asked_separately():
    """Regression: asking for "primary host or reservoir" in one question made
    zoonotic viruses answer with their origin (SARS-CoV-2 -> bat)."""
    q = build_questions()
    primary = json.dumps(q["primary_host"]["instructions"]).lower()
    assert "reservoir" not in primary.split("note")[0]  # not in the question itself
    assert "today" in primary and "not where it" in primary
    assert "reservoir" in json.dumps(q["reservoir_host"]["instructions"]).lower()


def test_parse_response_keeps_reservoir_distinct():
    call = parse_response(make_ev(), fake_response(primary="human", reservoir="bat"))
    assert (call.primary_host, call.reservoir_host) == ("human", "bat")
    assert call.reservoir_confidence == 0.8


def test_parse_response_and_hosts_called():
    call = parse_response(make_ev(), fake_response(human=0.6))
    assert call.primary_host == "companion_animal"
    assert call.hosts_called(0.5) == ["human", "companion_animal"]
    assert call.model == "jev-1.14.0"


def test_load_api_key_prefers_env(tmp_path, monkeypatch):
    env = tmp_path / ".env"
    env.write_text('export TYPESAFE_API_KEY="from-file"\n')
    monkeypatch.delenv("TYPESAFE_API_KEY", raising=False)
    assert load_api_key(env) == "from-file"
    monkeypatch.setenv("TYPESAFE_API_KEY", "from-env")
    assert load_api_key(env) == "from-env"


def test_load_api_key_missing(tmp_path, monkeypatch):
    monkeypatch.delenv("TYPESAFE_API_KEY", raising=False)
    assert load_api_key(tmp_path / ".env") is None


EFETCH_XML = """<?xml version="1.0" ?><TaxaSet>
<Taxon><TaxId>122929</TaxId><ScientificName>Norovirus GII</ScientificName><Rank>clade</Rank>
 <LineageEx>
  <Taxon><TaxId>10239</TaxId><ScientificName>Viruses</ScientificName><Rank>acellular root</Rank></Taxon>
  <Taxon><TaxId>11974</TaxId><ScientificName>Caliciviridae</ScientificName><Rank>family</Rank></Taxon>
  <Taxon><TaxId>142786</TaxId><ScientificName>Norovirus</ScientificName><Rank>genus</Rank></Taxon>
 </LineageEx></Taxon>
<Taxon><TaxId>142786</TaxId><ScientificName>Norovirus</ScientificName><Rank>genus</Rank>
 <LineageEx><Taxon><TaxId>11974</TaxId><ScientificName>Caliciviridae</ScientificName><Rank>family</Rank></Taxon></LineageEx></Taxon>
<Taxon><TaxId>11974</TaxId><ScientificName>Caliciviridae</ScientificName><Rank>family</Rank>
 <AkaTaxIds><TaxId>99999</TaxId></AkaTaxIds>
 <LineageEx><Taxon><TaxId>10239</TaxId><ScientificName>Viruses</ScientificName><Rank>acellular root</Rank></Taxon></LineageEx></Taxon>
<Taxon><TaxId>683172</TaxId><ScientificName>Astrovirus MLB2</ScientificName><Rank>species</Rank>
 <LineageEx>
  <Taxon><TaxId>39733</TaxId><ScientificName>Astroviridae</ScientificName><Rank>family</Rank></Taxon>
  <Taxon><TaxId>352926</TaxId><ScientificName>unclassified Astroviridae</ScientificName><Rank>no rank</Rank></Taxon>
 </LineageEx></Taxon>
<Taxon><TaxId>352926</TaxId><ScientificName>unclassified Astroviridae</ScientificName><Rank>no rank</Rank>
 <LineageEx><Taxon><TaxId>39733</TaxId><ScientificName>Astroviridae</ScientificName><Rank>family</Rank></Taxon></LineageEx></Taxon>
<Taxon><TaxId>2946635</TaxId><ScientificName>Kodimesavirinae</ScientificName><Rank>subfamily</Rank>
 <LineageEx><Taxon><TaxId>12058</TaxId><ScientificName>Picornaviridae</ScientificName><Rank>family</Rank></Taxon></LineageEx></Taxon>
</TaxaSet>"""


def test_parse_efetch_ranks_and_merged_ids():
    info = parse_efetch(EFETCH_XML)
    assert info["122929"].lineage_ranks == ["acellular root", "family", "genus"]
    assert info["99999"].current_taxid == "11974"
    assert info["99999"].name == "Caliciviridae"


@pytest.mark.parametrize("taxid,rank,expected", [
    ("122929", "genus", True),    # clade under a genus
    ("142786", "genus", True),    # the genus itself
    ("11974", "genus", False),    # family
    ("11974", "family", True),
    ("142786", "species", False),
    ("11974", "any", True),
    # A species with no genus anywhere in its lineage is still below genus.
    ("683172", "genus", True),
    ("683172", "species", True),
    ("683172", "family", True),
    # ...but the unclassified bin it hangs off is not.
    ("352926", "genus", False),
    ("352926", "family", True),
    ("2946635", "genus", False),  # subfamily is above genus
    ("2946635", "family", True),
])
def test_at_or_below(taxid, rank, expected):
    assert parse_efetch(EFETCH_XML)[taxid].at_or_below(rank) is expected


def test_filter_by_rank_drops_fills_names_and_follows_merges(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "resolve", lambda taxids, cache_file: parse_efetch(EFETCH_XML))
    kept = cli.filter_by_rank([("122929", None), ("11974", None), ("99999", None),
                               ("142786", "my name"), ("424242", None)], "genus", tmp_path / "c.json", tmp_path)
    assert kept == [("122929", "Norovirus GII"), ("142786", "my name")]
    dropped = list(csv.DictReader(open(tmp_path / "dropped_taxids.tsv"), delimiter="\t"))
    assert {d["taxid"]: d["reason"] for d in dropped} == {
        "11974": "above genus", "99999": "above genus", "424242": "not found in NCBI taxonomy"}


def _passthrough_resolve(monkeypatch):
    monkeypatch.setattr(cli, "resolve", lambda taxids, cache_file: {
        t: TaxonInfo(taxid=t, name=f"taxon {t}", rank="species", lineage_ranks=["genus"]) for t in taxids})


def test_cli_end_to_end_with_mocked_jev(tmp_path, monkeypatch):
    _passthrough_resolve(monkeypatch)
    ev = make_ev()
    cache = tmp_path / "cache"
    (cache / "vvsearch").mkdir(parents=True)
    (cache / "vvsearch" / f"{ev.taxid}.json").write_text(json.dumps(ev.to_dict()))
    tsv = tmp_path / "taxa.tsv"
    tsv.write_text("taxid\ttax_name\n1157338\tCanine astrovirus\n")

    calls = []

    def fake_system_one(self, state, questions):
        calls.append(state)
        return fake_response()

    monkeypatch.setenv("TYPESAFE_API_KEY", "test")
    monkeypatch.setattr(jev.JevClient, "system_one", fake_system_one)
    out = tmp_path / "out"
    args = ["--taxids-tsv", str(tsv), "--out", str(out), "--cache", str(cache)]
    assert cli.main(args) == 0
    assert len(calls) == 1

    rows = list(csv.DictReader(open(out / "host_calls.tsv"), delimiter="\t"))
    assert rows[0]["primary_host"] == "companion_animal"
    assert rows[0]["hosts_called"] == "companion_animal"
    html = (out / "report.html").read_text()
    assert "Canine astrovirus" in html and "Canis lupus familiaris" in html

    # Second run is served from the jev cache.
    assert cli.main(args) == 0
    assert len(calls) == 1


def test_cli_without_key_exits_with_instructions(tmp_path, monkeypatch):
    _passthrough_resolve(monkeypatch)
    monkeypatch.delenv("TYPESAFE_API_KEY", raising=False)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="TYPESAFE_API_KEY"):
        cli.main(["--taxid", "1", "--out", str(tmp_path / "o")])
