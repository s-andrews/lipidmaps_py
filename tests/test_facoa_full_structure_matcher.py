"""Full-structure FACoA addition: the product must carry the added acyl chain.

Mirror of the FA-release full-structure rule. Before this check the matcher
accepted any product whose totals differed by an available FaCoA, e.g.
LPC 16:0 + CoA 18:1 -> PC 17:0_17:1.
"""

from lipidmaps.data.matching import match_pathway_reactions
from lipidmaps.data.models.species_reaction import (
    ClassReaction,
    CompoundRequirement,
    ReactionType,
)

FACOA = ["CoA 16:0", "CoA 18:1", "CoA 20:4"]


def _pairs(lipids, reactant_class, product_class, facoa=FACOA):
    reaction = ClassReaction(
        reactant_class=reactant_class,
        product_class=product_class,
        compound_require=CompoundRequirement.FACOA,
        acyl_add=True,
    )
    assert reaction.reaction_type == ReactionType.FACOA_ADDITION
    result_set = match_pathway_reactions(
        lipid_names=lipids,
        reactions=[reaction],
        fa_names=[],
        facoa_names=facoa,
        use_full_structure=True,
    )
    result = next(iter(result_set.results.values()))
    return {(p.reactant.input_name, p.product.input_name) for p in result.pairs}


def test_product_without_added_chain_rejected():
    # 34:1 - 16:0 = 18:1 is in the pool, but PC 17:0_17:1 has no 18:1 chain.
    pairs = _pairs(["LPC 16:0", "LPC 18:1", "PC 16:0_18:1", "PC 17:0_17:1"], "LPC", "PC")
    assert pairs == {
        ("LPC 16:0", "PC 16:0_18:1"),
        ("LPC 18:1", "PC 16:0_18:1"),
    }


def test_chain_order_does_not_matter():
    # Legacy R builds PC(18:1_16:0) and misses this; order-independent here.
    assert _pairs(["LPC 18:1", "PC 16:0_18:1"], "LPC", "PC") == {("LPC 18:1", "PC 16:0_18:1")}


def test_repeated_chain_removes_one_copy():
    pairs = _pairs(["DG 16:0_18:1", "TG 16:0_18:1_18:1"], "DG", "TG")
    assert pairs == {("DG 16:0_18:1", "TG 16:0_18:1_18:1")}
    assert _pairs(["LPC 18:1", "PC 18:1_18:1"], "LPC", "PC") == {("LPC 18:1", "PC 18:1_18:1")}


def test_full_reactant_chains_must_match_remaining_chains():
    # DG 16:0_18:1 + CoA 18:1 has the right totals for TG 16:1_18:0_18:1 and the
    # product carries an 18:1, but the rest (16:1, 18:0) is not the reactant.
    assert _pairs(["DG 16:0_18:1", "TG 16:1_18:0_18:1"], "DG", "TG") == set()


def test_zero_placeholder_chains_ignored():
    assert _pairs(["LPC 16:0/0:0", "PC 16:0/18:1"], "LPC", "PC") == {
        ("LPC 16:0/0:0", "PC 16:0/18:1")
    }


def test_sum_level_reactant_kept_when_product_carries_chain():
    # DG 34:1 is a pseudo-chain; only the added chain can be checked.
    # TG 16:0_17:1_19:1 is 52:2 like TG 16:0_18:1_18:1 but carries no 18:1.
    assert _pairs(["DG 34:1", "TG 16:0_18:1_18:1", "TG 16:0_17:1_19:1"], "DG", "TG") == {
        ("DG 34:1", "TG 16:0_18:1_18:1")
    }


def test_sum_level_product_uses_totals():
    assert _pairs(["LPC 16:0", "PC 34:1"], "LPC", "PC") == {("LPC 16:0", "PC 34:1")}


def test_many_to_many_preserved():
    # One product from two lyso reactants, one reactant to two products.
    pairs = _pairs(
        ["LPC 16:0", "LPC 18:1", "PC 16:0_18:1", "PC 16:0_20:4", "PC 16:0_16:0"],
        "LPC",
        "PC",
    )
    assert pairs == {
        ("LPC 16:0", "PC 16:0_18:1"),
        ("LPC 18:1", "PC 16:0_18:1"),
        ("LPC 16:0", "PC 16:0_20:4"),
        ("LPC 16:0", "PC 16:0_16:0"),
    }
