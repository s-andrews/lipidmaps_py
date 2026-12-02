"""QuantifiedLipid.structure: RefMet name first, then LMSD abbrev, then input name."""
from lipidmaps.data.models.sample import QuantifiedLipid, LipidDataset, SampleMetadata
from lipidmaps.data.biopan_pathway_exporter import BioPANPathwayExporter


def _chains(lipid):
    return [c.notation for c in lipid.structure.chains]


def test_refmet_name_used_when_it_has_chains():
    lipid = QuantifiedLipid(input_name="PC(34:1)", standardized_name="PC 16:0_18:1", abbrev="PC 34:1", values={})
    assert _chains(lipid) == ["16:0", "18:1"]


def test_abbrev_is_first_fallback_for_trivial_refmet_name():
    # User uploaded the trivial name, so only LMSD's abbrev carries the chain.
    lipid = QuantifiedLipid(input_name="Oleoyl-CoA", standardized_name="Oleoyl-CoA", abbrev="CoA 18:1", values={})
    assert _chains(lipid) == ["18:1"]


def test_input_name_used_when_no_abbrev():
    lipid = QuantifiedLipid(input_name="FA(16:1)", standardized_name="Hexadecenoic acid", values={})
    assert _chains(lipid) == ["16:1"]


def test_abbrev_preferred_over_input_name():
    lipid = QuantifiedLipid(input_name="FA(16:0)", standardized_name="Palmitic acid", abbrev="FA 16:0", values={})
    assert lipid.structure.full_name == "FA 16:0"


def test_chainless_compound_keeps_previous_behaviour():
    lipid = QuantifiedLipid(input_name="Cholesterol", standardized_name="Cholesterol", values={})
    assert lipid.structure is not None
    assert lipid.structure.chains == []


def test_measured_facoa_detected_from_abbrev():
    samples = [SampleMetadata(sample_name="s1", group="g")]
    lipids = [
        QuantifiedLipid(input_name="Oleoyl-CoA", standardized_name="Oleoyl-CoA", abbrev="CoA 18:1", values={"s1": 1.0}),
        QuantifiedLipid(input_name="PC 16:0_18:1", values={"s1": 1.0}),
    ]
    dataset = LipidDataset(samples=samples, lipids=lipids)

    _, _, facoa_names = BioPANPathwayExporter(dataset=dataset)._get_matching_inputs(dataset)

    assert facoa_names == ["CoA 18:1"]
