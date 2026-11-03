"""Same-structure (chains carried over) matching, aligned with legacy R get_reaction_same_struct."""

import pytest

from lipidmaps.data.matching import match_pathway_reactions
from lipidmaps.data.models.species_reaction import ClassReaction, ReactionType


def _pairs(lipids, reactant_class, product_class):
    reaction = ClassReaction(reactant_class=reactant_class, product_class=product_class)
    assert reaction.reaction_type == ReactionType.SAME_STRUCTURE
    result_set = match_pathway_reactions(lipid_names=lipids, reactions=[reaction])
    result = next(iter(result_set.results.values()))
    return {(p.reactant.input_name, p.product.input_name) for p in result.pairs}


def test_full_structure_requires_identical_chains():
    pairs = _pairs(["PC 16:0_18:1", "PA 16:0_18:1", "PA 17:0_17:1", "PA 18:0_16:1"], "PC", "PA")
    assert pairs == {("PC 16:0_18:1", "PA 16:0_18:1")}


def test_full_structure_chain_order_matters_like_r():
    # R compares the bracketed chain string exactly, so listed order matters.
    assert _pairs(["PC 16:0_18:1", "PA 18:1_16:0"], "PC", "PA") == set()


def test_full_reactant_to_sum_product_uses_totals():
    assert _pairs(["PC 16:0_18:1", "PA 34:1", "PA 34:2"], "PC", "PA") == {("PC 16:0_18:1", "PA 34:1")}


def test_sum_reactant_to_full_product_uses_totals():
    assert _pairs(["PC 34:1", "PA 16:0_18:1", "PA 17:0_17:1"], "PC", "PA") == {
        ("PC 34:1", "PA 16:0_18:1"),
        ("PC 34:1", "PA 17:0_17:1"),
    }


def test_sum_level_unchanged():
    assert _pairs(["PC 34:1", "PC 36:2", "PA 34:1"], "PC", "PA") == {("PC 34:1", "PA 34:1")}


def test_ether_modifier_must_match():
    pairs = _pairs(["PC O-16:0_18:1", "PE O-16:0_18:1", "PE 16:0_18:1"], "PC", "PE")
    assert ("PC O-16:0_18:1", "PE 16:0_18:1") not in pairs


@pytest.mark.parametrize(
    "product, expected",
    [("SM d18:1/16:0", True), ("SM d18:0/16:1", False), ("SM d16:1/18:0", False)],
)
def test_sphingolipid_backbone_and_chain_must_match(product, expected):
    pairs = _pairs(["Cer d18:1/16:0", product], "Cer", "SM")
    assert (("Cer d18:1/16:0", product) in pairs) is expected
