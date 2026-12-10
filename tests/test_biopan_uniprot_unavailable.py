"""An unreachable UniProt must not abort a pathway run (genes are labels only)."""

import requests

from lipidmaps.data.biopan_pathway_exporter import BioPANPathwayExporter
from lipidmaps.data.models.reaction import ReactionData
from lipidmaps.data.models.sample import LipidDataset, SampleMetadata
from lipidmaps.data.models.uniprot import UniProtRheaClient


def _exporter():
    return BioPANPathwayExporter(
        dataset=LipidDataset(samples=[SampleMetadata(sample_name="s", group="g")], lipids=[])
    )


def test_uniprot_timeout_returns_no_genes_and_skips_further_lookups(monkeypatch):
    exporter = _exporter()
    calls = []

    def fail(self, rhea_id):
        calls.append(rhea_id)
        raise requests.exceptions.ConnectTimeout("rest.uniprot.org timed out")

    monkeypatch.setattr(UniProtRheaClient, "fetch_gene_records", fail)

    assert exporter._get_reaction_gene_symbols(ReactionData(rhea_id="10273")) == []
    assert exporter._get_reaction_gene_symbols(ReactionData(rhea_id="10274")) == []

    # Only the first reaction waits on UniProt; the rest of the run skips it.
    assert calls == ["10273"]
    # Failures are not cached, so a later run can still fetch the genes.
    assert "10273" not in exporter._uniprot_gene_lookup


def test_api_genes_still_used_when_uniprot_unavailable(monkeypatch):
    exporter = _exporter()

    def fail(self, rhea_id):
        raise requests.exceptions.ConnectionError("no route to host")

    monkeypatch.setattr(UniProtRheaClient, "fetch_gene_records", fail)

    reaction = ReactionData(rhea_id="10273", genes=[{"gene_symbol": "PLA2G4A"}])
    assert exporter._get_reaction_gene_symbols(reaction) == ["PLA2G4A"]


def test_unexpected_uniprot_error_is_not_fatal(monkeypatch):
    exporter = _exporter()

    def broken(self, rhea_id):
        raise ValueError("unparseable UniProt response")

    monkeypatch.setattr(UniProtRheaClient, "fetch_gene_records", broken)
    assert exporter._get_reaction_gene_symbols(ReactionData(rhea_id="10273")) == []


def test_uniprot_client_uses_short_limits_and_no_retries(monkeypatch):
    from lipidmaps.data.models import uniprot

    seen = {}

    def fake_get(url, **kwargs):
        seen.update(kwargs)
        raise requests.exceptions.ConnectTimeout("timed out")

    monkeypatch.setattr(uniprot, "get_with_retry", fake_get)
    client = UniProtRheaClient()
    try:
        client.fetch_gene_records("10273")
    except requests.exceptions.ConnectTimeout:
        pass
    assert seen["timeout"] == (5.0, 10.0)
    assert seen["max_retries"] == 0
