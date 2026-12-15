"""Fatty acids and acyl-CoAs are shown in LIPID MAPS shorthand after RefMet.

RefMet's name stays in ``standardized_name``; ``shorthand_name`` carries
"FA 18:1" / "CoA 18:1". Oxidised species (oxylipins, hydroxy acids) keep
their names. Different compounds that would share a shorthand are told
apart: the sum-composition row keeps it, specific compounds are named.
"""

from lipidmaps.data import BioPANPathwayExporter
from lipidmaps.data.models.reaction import CompoundComponent, ReactionData
from lipidmaps.data.models.sample import LipidDataset, QuantifiedLipid, SampleMetadata
from lipidmaps.data.utils.fatty_acyl_shorthand import assign_fatty_acyl_shorthand


def _lipid(name, standardized=None, abbrev=None, lm_id=None, values=None):
    lipid = QuantifiedLipid(input_name=name, standardized_name=standardized, lm_id=lm_id,
                            values=values or {})
    lipid.abbrev = abbrev
    return lipid


def _shorthand(*lipids):
    assign_fatty_acyl_shorthand(lipids)
    return [lipid.shorthand_name for lipid in lipids]


def test_refmet_names_become_shorthand():
    assert _shorthand(
        _lipid("Oleic acid", "Oleic acid", "FA 18:1", "LMFA01030002"),
        _lipid("FA(20:3)", "Eicosatrienoic acid"),
        _lipid("FA(16:0)", "Palmitic acid", "FA 16:0", "LMFA01010001"),
    ) == ["FA 18:1", "FA 20:3", "FA 16:0"]


def test_refmet_name_left_unchanged():
    lipid = _lipid("Oleic acid", "Oleic acid", "FA 18:1", "LMFA01030002")
    _shorthand(lipid)
    assert lipid.standardized_name == "Oleic acid"


def test_acyl_coa_becomes_coa_shorthand():
    assert _shorthand(
        _lipid("FaCoA(18:1)", "Oleoyl-CoA"),
        _lipid("FaCoA(18:3)", "gamma-Linolenoyl-CoA", "CoA 18:3", "LMFA07050322"),
    ) == ["CoA 18:1", "CoA 18:3"]


def test_oxidised_species_keep_their_names():
    assert _shorthand(
        _lipid("PGD2", "PGD2", "FA 20:4;O3", "LMFA03010004"),
        _lipid("2-Hydroxybutyric acid", "2-Hydroxybutyric acid", "FA 4:0;O", "LMFA01050002"),
        _lipid("Cholyl-CoA", "Cholyl-CoA", "CoA 24:0;O4", "LMFA07050999"),
    ) == [None, None, None]


def test_specific_compound_distinguished_from_sum_composition():
    assert _shorthand(
        _lipid("Arachidonic acid", "Arachidonic acid", "FA 20:4", "LMFA01030001"),
        _lipid("FA(20:4)", "Eicosatetraenoic acid"),
    ) == ["FA 20:4 (Arachidonic acid)", "FA 20:4"]


def test_isomers_both_named_when_sharing_a_shorthand():
    assert _shorthand(
        _lipid("Oleic acid", "Oleic acid", "FA 18:1", "LMFA01030002"),
        _lipid("Vaccenic acid", "Vaccenic acid", "FA 18:1", "LMFA01030038"),
        _lipid("FA(18:1)", "Octadecenoic acid"),
    ) == ["FA 18:1 (Oleic acid)", "FA 18:1 (Vaccenic acid)", "FA 18:1"]


def test_duplicate_rows_share_one_name():
    assert _shorthand(
        _lipid("Arachidonic acid", "Arachidonic acid", "FA 20:4", "LMFA01030001"),
        _lipid("AA", "Arachidonic acid", "FA 20:4", "LMFA01030001"),
    ) == ["FA 20:4", "FA 20:4"]


def test_reassigning_is_stable():
    lipids = [_lipid("Arachidonic acid", "Arachidonic acid", "FA 20:4", "LMFA01030001"),
              _lipid("FA(20:4)", "Eicosatetraenoic acid")]
    first = _shorthand(*lipids)
    assert _shorthand(*lipids) == first


# --- BioPAN -------------------------------------------------------------------

CASE = ["case_1", "case_2", "case_3"]
CTRL = ["ctrl_1", "ctrl_2", "ctrl_3"]
HI = {"ctrl_1": 12.0, "ctrl_2": 11.0, "ctrl_3": 10.0, "case_1": 6.0, "case_2": 6.5, "case_3": 7.0}
LO = {"ctrl_1": 3.0, "ctrl_2": 2.5, "ctrl_3": 2.0, "case_1": 12.0, "case_2": 11.0, "case_3": 10.0}


def _arachidonic_to_pgg2_dataset():
    samples = [SampleMetadata(sample_name=s, group="control") for s in CTRL]
    samples += [SampleMetadata(sample_name=s, group="case") for s in CASE]
    lipids = [
        _lipid("Arachidonic acid", "Arachidonic acid", "FA 20:4", "LMFA01030001", dict(HI)),
        _lipid("FA(20:4)", "Eicosatetraenoic acid", values=dict(LO)),
        _lipid("PGG2", "PGG2", "FA 20:4;O4", "LMFA03010009", dict(LO)),
        _lipid("Cholic acid", "Cholic acid", "ST 24:0;O5", "LMST04010001", dict(HI)),
        _lipid("Cholyl-CoA", "Cholyl-CoA", "CoA 24:0;O4", "LMST05030018", dict(LO)),
    ]
    assign_fatty_acyl_shorthand(lipids)
    dataset = LipidDataset(samples=samples, lipids=lipids)
    dataset.reactions = [
        ReactionData(
            reactants=[CompoundComponent(compound_name="FA 20:4", compound_lm_id="LMFA01030001", compound_headgroup="FA")],
            products=[CompoundComponent(compound_name="FA 20:4;O4", compound_lm_id="LMFA03010009", compound_headgroup="FA")],
        ),
        ReactionData(
            reactants=[CompoundComponent(compound_name="Cholic acid", compound_lm_id="LMST04010001", compound_headgroup="ST")],
            products=[CompoundComponent(compound_name="Cholyl-CoA", compound_lm_id="LMST05030018", compound_headgroup="ST")],
        ),
    ]
    return dataset


def test_biopan_shows_shorthand_and_still_matches_named_compounds():
    """Arachidonic acid is shown as "FA 20:4 (Arachidonic acid)", which parses
    to headgroup FA rather than its own class; its named-compound reaction to
    PGG2 must still match, be labelled with that name and be scored from its
    own row. Cholyl-CoA (parses as acyl CoA) is matched the same way."""
    dataset = _arachidonic_to_pgg2_dataset()
    exporter = BioPANPathwayExporter(dataset=dataset)
    result_set, reaction_lookup = exporter.build_reaction_match_set(dataset)
    matched = {
        (res.class_reaction.reactant_class, res.class_reaction.product_class): res.pairs_matched
        for res in result_set.results.values()
    }
    assert matched.get(("FA 20:4 (Arachidonic acid)", "PGG2")) == 1
    assert matched.get(("Cholic acid", "Cholyl-CoA")) == 1

    edges = exporter._build_reaction_edges(
        disease_group="case", control_group="control", level="species", dataset=dataset,
        result_set=result_set, reaction_lookup=reaction_lookup, paired=False, mode="active",
    )
    by_pair = {(e["source_label"], e["target_label"]): e["score"] for e in edges}
    assert ("FA 20:4 (Arachidonic acid)", "PGG2") in by_pair
    assert by_pair[("FA 20:4 (Arachidonic acid)", "PGG2")] != 0  # scored from the AA row's values
    assert by_pair[("Cholic acid", "Cholyl-CoA")] != 0
