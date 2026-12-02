"""Helpers kept for diagnostics: legacy-style pair grouping, reaction lookup,
sum-composition comparison and bulk structure parsing."""
from lipidmaps.data.models.sample import LipidDataset, QuantifiedLipid
from lipidmaps.data.models.species_reaction import (
    ClassReaction,
    PathwayReactionSet,
    ReactionMatchResult,
    SpeciesReactionPair,
)
from lipidmaps.data.utils.chain_parser import parse_lipid


def _lpc_pc_result() -> ReactionMatchResult:
    reaction = ClassReaction(reactant_class="LPC", product_class="PC")
    pair = lambda r, p: SpeciesReactionPair(reactant=parse_lipid(r), product=parse_lipid(p), class_reaction=reaction)
    return ReactionMatchResult(
        class_reaction=reaction,
        pairs=[pair("LPC 14:0", "PC 30:1"), pair("LPC 14:0", "PC 32:1"), pair("LPC 16:0", "PC 34:1")],
    )


def test_grouped_by_reactant_matches_legacy_pair_file_shape():
    # Legacy reaction/lpc,pc.csv: one row per reactant with its products.
    grouped = _lpc_pc_result().get_grouped_by_reactant()
    assert [(r.full_name, [p.full_name for p in prods]) for r, prods in grouped] == [
        ("LPC 14:0", ["PC 30:1", "PC 32:1"]),
        ("LPC 16:0", ["PC 34:1"]),
    ]


def test_get_result_looks_up_case_insensitively():
    result = _lpc_pc_result()
    result_set = PathwayReactionSet(results={"lpc,pc": result})
    assert result_set.get_result("LPC", "PC") is result
    assert result_set.get_result("PC", "LPC") is None


def test_matches_sum_composition_compares_totals_only():
    assert parse_lipid("PC 16:0_18:1").matches_sum_composition(parse_lipid("PC 34:1"))
    assert parse_lipid("FA(16:0)").matches_sum_composition(parse_lipid("FA 16:0"))  # input vs LMSD abbrev
    assert not parse_lipid("PC 34:1").matches_sum_composition(parse_lipid("PC 34:2"))


def test_get_structures_parses_and_skips_unparseable():
    dataset = LipidDataset(samples=[], lipids=[
        QuantifiedLipid(input_name="FA(16:1)", standardized_name="Hexadecenoic acid", values={}),
        QuantifiedLipid(input_name="PC 16:0_18:1", values={}),
    ])
    assert [s.full_name for s in dataset.get_structures()] == ["FA 16:1", "PC 16:0_18:1"]
