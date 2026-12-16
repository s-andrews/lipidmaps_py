"""Regression tests for FA/CoA pool construction and ratio scoring.

These lock in two behaviours:

1. The FA / acyl-CoA pools are the *union* of reaction-extracted, dataset-named
   and dataset-inferred species, so a sparse reaction-derived set (e.g. only
   FA 16:0) can no longer short-circuit the richer set inferred from the
   dataset's full-structure acyl chains. Mono-acyl (lyso) self-inference is
   gated on the dataset having no measured FA/FaCoA, mirroring legacy
   (parse_data.r): lyso/CE/sphingo chains seed the pool only when no fatty
   acids are measured. When FAs *are* measured, an LPS species must not seed
   the FA that then validates its own PS->LPS release (which would over-match
   release pairs and inflate the subclass z-score).

2. `_compute_ratio_zscore` follows the legacy R rules for missing/zero values:
   any missing per-sample aggregate makes the reaction unscorable (z = 0), and
   zero-reactant samples are dropped (with R's union-index behaviour for
   balanced unpaired designs and the ``l < n - 1`` guard).
"""

from lipidmaps.data import BioPANPathwayExporter
from lipidmaps.data.models.reaction import CompoundComponent, ReactionData
from lipidmaps.data.models.sample import LipidDataset, QuantifiedLipid, SampleMetadata
from lipidmaps.data.models.species_reaction import ClassReaction, CompoundRequirement


def _fa_reaction(abbrev: str, lm_id: str = "LMFA01010001") -> ReactionData:
    """A reaction whose product is an LM-ID'd fatty acid (feeds extract_fa)."""
    return ReactionData(
        reactants=[CompoundComponent(compound_name="PS", compound_headgroup="PS")],
        products=[CompoundComponent(compound_abbrev=abbrev, compound_name=abbrev, compound_lm_id=lm_id)],
    )


def _ps_lps_dataset() -> LipidDataset:
    """Sum-level PS reactants + LPS products across several acyl chains.

    The only reaction-derived FA is the sparse FA 16:0; the inferred pool from
    the LPS lyso species is much richer (18:0, 18:1, 20:4, 22:6).
    """
    samples = [SampleMetadata(sample_name=f"ctrl_{i}", group="control") for i in range(1, 5)]
    samples += [SampleMetadata(sample_name=f"case_{i}", group="case") for i in range(1, 5)]

    def lipid(name, ctrl, case):
        values = {f"ctrl_{i}": ctrl[i - 1] for i in range(1, 5)}
        values.update({f"case_{i}": case[i - 1] for i in range(1, 5)})
        return QuantifiedLipid(input_name=name, values=values)

    lipids = [
        lipid("PS(34:0)", [20, 22, 19, 21], [18, 17, 19, 16]),
        lipid("PS(34:1)", [30, 31, 29, 30], [25, 26, 24, 25]),
        lipid("PS(36:4)", [40, 42, 39, 41], [35, 34, 36, 33]),
        lipid("PS(38:6)", [15, 16, 14, 15], [12, 13, 11, 12]),
        lipid("LPS(18:0)", [2.0, 2.2, 1.8, 2.1], [3.5, 3.8, 3.2, 3.6]),
        lipid("LPS(18:1)", [1.5, 1.6, 1.4, 1.5], [2.4, 2.5, 2.3, 2.4]),
        lipid("LPS(20:4)", [1.0, 1.1, 0.9, 1.0], [1.6, 1.7, 1.5, 1.6]),
        lipid("LPS(22:6)", [0.8, 0.9, 0.7, 0.8], [1.3, 1.4, 1.2, 1.3]),
    ]
    dataset = LipidDataset(samples=samples, lipids=lipids)
    dataset.reactions = [_fa_reaction("FA 16:0")]
    return dataset


def test_lyso_seeds_fa_pool_when_no_measured_fa():
    """Legacy synthesises an FA pool from lyso/CE/sphingo chains when the
    dataset has no measured FA. _ps_lps_dataset carries no FA species, so the
    LPS chains DO seed the pool."""
    dataset = _ps_lps_dataset()
    exporter = BioPANPathwayExporter(dataset=dataset)

    _, fa_names, _ = exporter._get_matching_inputs(dataset)

    for seeded in ("FA 18:0", "FA 18:1", "FA 20:4", "FA 22:6"):
        assert seeded in fa_names, f"{seeded} should be seeded from LPS when no FA is measured"


def test_nothing_measured_pools_come_only_from_listed_classes():
    """With neither FA nor FaCoA measured, FA and CoA are generated from the
    chains of LPA, LPC, LPE, LPI, LPS, LPG, CE, Cer, dhCer, SM and dhSM only:
    not from reaction compounds (the FA 16:0 in _ps_lps_dataset's reactions),
    not from other classes (MG, full-structure PC), and both pools use the
    same chains."""
    dataset = _ps_lps_dataset()
    values = {s.sample_name: 1.0 for s in dataset.samples}
    for name in ("MG 14:0", "PC 15:0_17:0", "Cer 18:1;O2/12:0"):
        dataset.lipids.append(QuantifiedLipid(input_name=name, values=values))
    exporter = BioPANPathwayExporter(dataset=dataset)

    _, fa_names, facoa_names = exporter._get_matching_inputs(dataset)

    expected = ["18:0", "18:1", "20:4", "22:6", "12:0"]
    assert fa_names == [f"FA {c}" for c in expected]
    assert facoa_names == [f"CoA {c}" for c in expected]


def test_lyso_excluded_from_fa_pool_when_fa_measured():
    """Once any FA is measured, legacy stops synthesising from lyso
    chains, so an LPS product no longer seeds the FA that validates its own
    release. The measured, processed FA stay; the lyso-only chains drop out."""
    dataset = _ps_lps_dataset()
    # Measured FA 16:0 and 18:0 are linked by elongation, so both are processed.
    values = {s.sample_name: 1.0 for s in dataset.samples}
    dataset.lipids.append(QuantifiedLipid(input_name="FA(16:0)", values=values))
    dataset.lipids.append(QuantifiedLipid(input_name="FA(18:0)", values=values))
    exporter = BioPANPathwayExporter(dataset=dataset)

    _, fa_names, _ = exporter._get_matching_inputs(dataset)

    assert fa_names == ["FA(16:0)", "FA(18:0)"]  # measured, processed FA only
    for excluded in ("FA 18:1", "FA 20:4", "FA 22:6"):
        assert excluded not in fa_names, f"{excluded} should not be lyso-seeded once FA is measured"


def test_unprocessed_measured_fa_not_released_in_legacy_mode():
    """Legacy releases only *processed* measured FA (fa_processed_gr): an FA with
    no elongation/desaturation link to another measured FA is left out, so with
    FA 16:0 measured on its own there is nothing to release."""
    dataset = _ps_lps_dataset()
    values = {s.sample_name: 1.0 for s in dataset.samples}
    dataset.lipids.append(QuantifiedLipid(input_name="FA(16:0)", values=values))
    exporter = BioPANPathwayExporter(dataset=dataset, legacy_substrate_consumption=True)

    _, fa_names, _ = exporter._get_matching_inputs(dataset)

    assert fa_names == []


def test_all_measured_fa_released_by_default():
    """By default every measured unmodified FA may be released, including FA with
    no step in the FA network (14:0, 22:6) or no measured network neighbour.
    Oxidised FA (oxylipins) are not part of the release pool."""
    dataset = _ps_lps_dataset()
    values = {s.sample_name: 1.0 for s in dataset.samples}
    for name in ("FA(16:0)", "FA 14:0", "FA 22:6", "FA 20:4;O3"):
        dataset.lipids.append(QuantifiedLipid(input_name=name, values=values))
    exporter = BioPANPathwayExporter(dataset=dataset)

    _, fa_names, _ = exporter._get_matching_inputs(dataset)

    assert fa_names == ["FA(16:0)", "FA 14:0", "FA 22:6"]


def test_full_structure_chains_not_pooled_when_fa_measured():
    """With measured FA, legacy releases only those (processed) FA: chains
    inferred from full-structure species (FA 18:1 from PC 16:0_18:1) are not
    added to the release pool."""
    samples = [SampleMetadata(sample_name="s1", group="g")]
    lipids = [
        QuantifiedLipid(input_name="PC 16:0_18:1", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA(16:0)", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA(18:0)", values={"s1": 1.0}),
    ]
    dataset = LipidDataset(samples=samples, lipids=lipids)
    exporter = BioPANPathwayExporter(dataset=dataset)

    _, fa_names, _ = exporter._get_matching_inputs(dataset)

    assert fa_names == ["FA(16:0)", "FA(18:0)"]
    assert "FA 18:1" not in fa_names


def test_measured_fa_seed_facoa_pool_when_no_facoa_measured():
    """Legacy adds FACoA(x) for every measured FA(x) when no FACoA is measured,
    and nothing else. Every measured FA (processed or not) yields its CoA;
    modified FA do not; chains of full-structure lipids are not added."""
    samples = [SampleMetadata(sample_name="s1", group="g")]
    lipids = [
        QuantifiedLipid(input_name="PC 16:0_18:1", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA(20:4)", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA 22:6", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA 20:4;O", values={"s1": 1.0}),
    ]
    dataset = LipidDataset(samples=samples, lipids=lipids)
    exporter = BioPANPathwayExporter(dataset=dataset)

    _, _, facoa_names = exporter._get_matching_inputs(dataset)

    assert facoa_names == ["CoA 20:4", "CoA 22:6"]  # measured FA only


def test_measured_fa_replace_common_facoa_fallback():
    """With measured FA but no full-structure chains, the CoA pool comes from the
    measured FA instead of the generic common-FA list."""
    samples = [SampleMetadata(sample_name="s1", group="g")]
    lipids = [
        QuantifiedLipid(input_name="FA(18:0)", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA(18:1)", values={"s1": 1.0}),
        QuantifiedLipid(input_name="LPC 18:1", values={"s1": 1.0}),
    ]
    dataset = LipidDataset(samples=samples, lipids=lipids)
    exporter = BioPANPathwayExporter(dataset=dataset)

    _, _, facoa_names = exporter._get_matching_inputs(dataset)

    assert facoa_names == ["CoA 18:0", "CoA 18:1"]


def _measured_fa_and_facoa_dataset() -> LipidDataset:
    samples = [SampleMetadata(sample_name="s1", group="g")]
    lipids = [
        QuantifiedLipid(input_name="PC 16:0_18:1", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA(16:0)", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA(18:1)", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FA 20:4;O", values={"s1": 1.0}),
        QuantifiedLipid(input_name="FaCoA(18:1)", values={"s1": 1.0}),
    ]
    return LipidDataset(samples=samples, lipids=lipids)


def test_measured_facoa_used_alone_when_disabled():
    """With facoa_from_measured_fa=False and measured FaCoA, the CoA pool is
    exactly the measured CoA."""
    dataset = _measured_fa_and_facoa_dataset()
    exporter = BioPANPathwayExporter(dataset=dataset, facoa_from_measured_fa=False)

    _, _, facoa_names = exporter._get_matching_inputs(dataset)

    assert facoa_names == ["FaCoA(18:1)"]


def test_facoa_from_measured_fa_extends_measured_facoa_pool():
    """facoa_from_measured_fa adds one CoA per measured plain FA on top of the
    measured CoA; no chain-parsed CoA (PC 16:0_18:1) and no oxidised FA."""
    dataset = _measured_fa_and_facoa_dataset()
    exporter = BioPANPathwayExporter(dataset=dataset, facoa_from_measured_fa=True)

    _, _, facoa_names = exporter._get_matching_inputs(dataset)

    assert facoa_names == ["FaCoA(18:1)", "CoA 16:0", "CoA 18:1"]


def test_facoa_from_measured_fa_is_default():
    """The FA-derived CoA extension is on unless explicitly disabled, in the
    exporter, DataManager and the BioPAN CLI."""
    from lipidmaps.biopan_cli import build_parser
    from lipidmaps.data.data_manager import DataManager

    assert BioPANPathwayExporter().facoa_from_measured_fa is True
    assert DataManager().facoa_from_measured_fa is True
    parser = build_parser()
    assert parser.parse_args(["sess"]).facoa_from_measured_fa is True
    assert parser.parse_args(["sess", "--no-facoa-from-measured-fa"]).facoa_from_measured_fa is False


def test_facoa_from_measured_fa_uses_separate_match_set_cache(tmp_path):
    output_dir = tmp_path / "biopan"
    default = BioPANPathwayExporter(facoa_from_measured_fa=False)._match_set_cache_path(output_dir).name
    extended = BioPANPathwayExporter(facoa_from_measured_fa=True)._match_set_cache_path(output_dir).name
    both = BioPANPathwayExporter(
        facoa_from_measured_fa=True, legacy_substrate_consumption=True
    )._match_set_cache_path(output_dir).name

    assert len({default, extended, both}) == 3


def test_release_reaction_scores_full_matched_species_set():
    dataset = _ps_lps_dataset()
    # Every PS -> LPS pair here releases FA 16:0. With nothing measured, FA are
    # generated from lyso/CE/sphingo chains only, so a lyso 16:0 supplies it
    # (LPC is not part of PS -> LPS).
    values = {s.sample_name: 1.0 for s in dataset.samples}
    dataset.lipids.append(QuantifiedLipid(input_name="LPC(16:0)", values=values))
    exporter = BioPANPathwayExporter(
        dataset=dataset,
        class_reactions=[ClassReaction(reactant_class="PS", product_class="LPS", compound_require=CompoundRequirement.FA)],
    )
    result_set, _ = exporter.build_reaction_match_set(dataset)
    diag = exporter.diagnose_reaction(
        "PS,LPS", disease_group="case", control_group="control", level="class", mode="active", result_set=result_set,
    )

    # All four LPS products participate, not just the FA-16:0 subset.
    assert diag["product_species"] == ["LPS(18:0)", "LPS(18:1)", "LPS(20:4)", "LPS(22:6)"]
    assert diag["pairs_matched"] >= 4
    assert diag["n_disease_used"] == 4 and diag["n_control_used"] == 4
    # LPS rises relative to PS in the case group -> active (positive) z.
    assert diag["z_score"] > 0


def test_legacy_substrate_consumption_drops_orphan_reactant():
    """Legacy greedy consumption (get_reaction_fa_coa) assigns each product to a
    single reactant and drops reactants left with none. Called without an
    order_key the fallback order is ascending (carbons, double_bonds)."""
    from lipidmaps.data.models.species_reaction import (
        PathwayReactionSet,
        ReactionMatchResult,
        SpeciesReactionPair,
    )
    from lipidmaps.data.utils.chain_parser import ChainParser

    parser = ChainParser()
    cr = ClassReaction(
        reactant_class="LPC",
        product_class="PC",
        compound_require=CompoundRequirement.FACOA,
        acyl_add=True,
    )

    def pair(reactant: str, product: str) -> SpeciesReactionPair:
        return SpeciesReactionPair(
            reactant=parser.parse(reactant), product=parser.parse(product), class_reaction=cr
        )

    # Both LPC 16:0 and LPC 18:0 can form the single product PC 34:0.
    def fresh_pairs():
        return [pair("LPC 16:0", "PC 34:0"), pair("LPC 18:0", "PC 34:0")]

    exporter = BioPANPathwayExporter(
        dataset=LipidDataset(samples=[SampleMetadata(sample_name="s", group="g")], lipids=[]),
        legacy_substrate_consumption=True,
    )

    result = ReactionMatchResult(class_reaction=cr, pairs=fresh_pairs())
    rs = PathwayReactionSet(results={"lpc,pc": result})
    exporter._apply_legacy_substrate_consumption(rs)
    surviving = {(p.reactant.total_carbons, p.reactant.total_double_bonds) for p in result.pairs}
    # LPC 16:0 (sorted first) claims PC 34:0; LPC 18:0 is left with no product.
    assert surviving == {(16, 0)}

    # With two products, both reactants survive (one product each).
    result2 = ReactionMatchResult(
        class_reaction=cr,
        pairs=[pair("LPC 16:0", "PC 34:0"), pair("LPC 18:0", "PC 34:0"), pair("LPC 18:0", "PC 36:0")],
    )
    rs2 = PathwayReactionSet(results={"lpc,pc": result2})
    exporter._apply_legacy_substrate_consumption(rs2)
    surviving2 = {(p.reactant.total_carbons, p.reactant.total_double_bonds) for p in result2.pairs}
    assert surviving2 == {(16, 0), (18, 0)}


def _lpc_pc_consumption_fixture(input_names):
    """LPC 16:0 and LPC 18:0 both able to form the single product PC 34:0."""
    from lipidmaps.data.models.species_reaction import (
        PathwayReactionSet,
        ReactionMatchResult,
        SpeciesReactionPair,
    )
    from lipidmaps.data.utils.chain_parser import ChainParser

    parser = ChainParser()
    cr = ClassReaction(
        reactant_class="LPC",
        product_class="PC",
        compound_require=CompoundRequirement.FACOA,
        acyl_add=True,
    )
    pairs = [
        SpeciesReactionPair(reactant=parser.parse(r), product=parser.parse("PC 34:0"), class_reaction=cr)
        for r in ("LPC 16:0", "LPC 18:0")
    ]
    result = ReactionMatchResult(class_reaction=cr, pairs=pairs)
    dataset = LipidDataset(
        samples=[SampleMetadata(sample_name="s", group="g")],
        lipids=[QuantifiedLipid(input_name=n, values={"s": 1.0}) for n in input_names],
    )
    exporter = BioPANPathwayExporter(dataset=dataset, legacy_substrate_consumption=True)
    return exporter, dataset, result, PathwayReactionSet(results={"lpc,pc": result})


def test_legacy_substrate_consumption_follows_input_row_order():
    """Legacy r_match is the input file's first column filtered by class, never
    sorted, so the reactant listed first claims the shared product even when it
    has more carbons."""
    exporter, dataset, result, rs = _lpc_pc_consumption_fixture(
        ["LPC(18:0)", "PC(34:0)", "LPC(16:0)"]
    )
    exporter._apply_legacy_substrate_consumption(rs, order_key=exporter._dataset_order_key(dataset))
    assert {p.reactant.total_carbons for p in result.pairs} == {18}


def test_legacy_order_key_matches_collapsed_sum_composition():
    """When levels differ legacy collapses full names to sum composition and
    keeps the first occurrence; the row-order key must find those rows too."""
    exporter, dataset, result, rs = _lpc_pc_consumption_fixture(
        ["LPC 18:0/0:0", "PC 16:0_18:0", "LPC 16:0/0:0"]
    )
    order_key = exporter._dataset_order_key(dataset)
    keys = sorted(order_key(p.reactant) for p in result.pairs)
    # Both reactants resolve to their input rows, not the unknown/size fallback.
    assert [k[0] for k in keys] == [0, 2]
    exporter._apply_legacy_substrate_consumption(rs, order_key=order_key)
    assert {p.reactant.total_carbons for p in result.pairs} == {18}


def test_build_reaction_match_set_uses_row_order_in_legacy_mode(monkeypatch):
    """build_reaction_match_set must pass the dataset row-order key."""
    import lipidmaps.data.biopan_pathway_exporter as mod

    exporter, dataset, result, rs = _lpc_pc_consumption_fixture(
        ["LPC(18:0)", "PC(34:0)", "LPC(16:0)"]
    )
    monkeypatch.setattr(mod, "match_pathway_reactions", lambda **kwargs: rs)
    monkeypatch.setattr(exporter, "_extract_class_reactions", lambda ds: ([], {}))
    monkeypatch.setattr(exporter, "_get_matching_inputs", lambda ds: ([], [], []))
    out, _ = exporter.build_reaction_match_set(dataset)
    assert {p.reactant.total_carbons for p in out.results["lpc,pc"].pairs} == {18}


def test_legacy_substrate_consumption_skips_cardiolipin_and_same_structure():
    """Legacy only consumes in get_reaction_fa_coa (FA release / FACoA addition).
    PG -> CL stays all-to-all and same-structure reactions keep every pair; a
    greedy pass there collapsed PG -> CL to a single PG (on a real dataset:
    z 1.877 vs legacy -0.137)."""
    from lipidmaps.data.models.species_reaction import (
        PathwayReactionSet,
        ReactionMatchResult,
        SpeciesReactionPair,
    )
    from lipidmaps.data.utils.chain_parser import ChainParser

    parser = ChainParser()
    exporter = BioPANPathwayExporter(
        dataset=LipidDataset(samples=[SampleMetadata(sample_name="s", group="g")], lipids=[]),
        legacy_substrate_consumption=True,
    )

    cl = ClassReaction(reactant_class="PG", product_class="CL")
    cl_pairs = [
        SpeciesReactionPair(reactant=parser.parse(r), product=parser.parse(p), class_reaction=cl)
        for r in ("PG 34:1", "PG 36:2")
        for p in ("CL 70:3", "CL 72:4")
    ]
    same = ClassReaction(reactant_class="PC", product_class="PA")
    same_pairs = [
        SpeciesReactionPair(reactant=parser.parse("PC 34:1"), product=parser.parse("PA 34:1"), class_reaction=same),
        SpeciesReactionPair(reactant=parser.parse("PC(34:1)"), product=parser.parse("PA 34:1"), class_reaction=same),
    ]
    cl_result = ReactionMatchResult(class_reaction=cl, pairs=list(cl_pairs))
    same_result = ReactionMatchResult(class_reaction=same, pairs=list(same_pairs))
    rs = PathwayReactionSet(results={"pg,cl": cl_result, "pc,pa": same_result})

    exporter._apply_legacy_substrate_consumption(rs)

    assert len(cl_result.pairs) == 4
    assert {p.reactant.full_name for p in cl_result.pairs} == {p.reactant.full_name for p in cl_pairs}
    assert len(same_result.pairs) == 2


def test_missing_aggregate_makes_reaction_unscorable():
    exporter = BioPANPathwayExporter()
    # A None product sum on one sample -> R's na_values guard -> z 0.
    z = exporter._compute_ratio_zscore(
        disease_products=[2.0, None, 2.2, 2.1],
        disease_reactants=[10.0, 10.0, 11.0, 10.5],
        control_products=[1.0, 1.1, 0.9, 1.0],
        control_reactants=[10.0, 10.0, 10.0, 10.0],
        alt="greater",
        paired=False,
    )
    assert z == 0.0


def test_zero_reactant_samples_dropped_union_index():
    exporter = BioPANPathwayExporter()
    # ctrl position 0 has a zero reactant -> that position is dropped from BOTH
    # groups (R union-index behaviour), leaving 3 paired-by-position samples.
    selected = exporter._select_ratio_vectors(
        disease_products=[2.0, 2.1, 2.2, 2.3],
        disease_reactants=[10.0, 10.0, 10.0, 10.0],
        control_products=[1.0, 1.1, 0.9, 1.0],
        control_reactants=[0.0, 10.0, 10.0, 10.0],
        paired=False,
    )
    assert selected is not None
    disease_ratios, control_ratios = selected
    assert len(disease_ratios) == 3 and len(control_ratios) == 3


def test_sphingomyelin_synthase_decomposed_to_cer_sm_edge():
    """Multi-substrate SM synthase yields a Cer->SM backbone class reaction.

    'PC; Ceramide -> 1,2-DG; Sphingomyelin' is a 2-in/2-out reaction that the
    1:1 extraction rule skips; the sphingoid backbone passes through unchanged,
    so a same-structure Cer->SM edge must be derived from it. dhCer->dhSM is
    derived likewise.
    """
    dataset = LipidDataset(samples=[SampleMetadata(sample_name="s1", group="g")], lipids=[])
    dataset.reactions = [
        ReactionData(
            reactants=[
                CompoundComponent(compound_name="PC", compound_headgroup="PC"),
                CompoundComponent(compound_name="Ceramide", compound_headgroup="Cer"),
            ],
            products=[
                CompoundComponent(compound_name="1,2-DG", compound_headgroup="DG"),
                CompoundComponent(compound_name="Sphingomyelin", compound_headgroup="SM"),
            ],
        ),
        ReactionData(
            reactants=[
                CompoundComponent(compound_name="PC", compound_headgroup="PC"),
                CompoundComponent(compound_name="Dihydroceramide", compound_headgroup="dhCer"),
            ],
            products=[
                CompoundComponent(compound_name="1,2-DG", compound_headgroup="DG"),
                CompoundComponent(compound_name="Dihydrosphingomyelin", compound_headgroup="dhSM"),
            ],
        ),
    ]
    exporter = BioPANPathwayExporter(dataset=dataset)
    class_reactions, _ = exporter._extract_class_reactions(dataset)
    keys = {(cr.reactant_class, cr.product_class) for cr in class_reactions}
    assert ("Cer", "SM") in keys
    assert ("dhCer", "dhSM") in keys
    # Backbone passes through unchanged -> same-structure (no compound required).
    cer_sm = next(cr for cr in class_reactions if (cr.reactant_class, cr.product_class) == ("Cer", "SM"))
    assert cer_sm.compound_require == CompoundRequirement.NONE


def test_multisubstrate_without_single_sphingo_pair_is_skipped():
    """A 2-in/2-out reaction with no clean single sphingo pairing adds no edge."""
    dataset = LipidDataset(samples=[SampleMetadata(sample_name="s1", group="g")], lipids=[])
    dataset.reactions = [
        ReactionData(
            reactants=[
                CompoundComponent(compound_name="PC", compound_headgroup="PC"),
                CompoundComponent(compound_name="MG", compound_headgroup="MG"),
            ],
            products=[
                CompoundComponent(compound_name="1,2-DG", compound_headgroup="DG"),
                CompoundComponent(compound_name="LPC", compound_headgroup="LPC"),
            ],
        ),
    ]
    exporter = BioPANPathwayExporter(dataset=dataset)
    class_reactions, _ = exporter._extract_class_reactions(dataset)
    assert class_reactions == []


def test_too_many_zero_reactants_unscorable():
    exporter = BioPANPathwayExporter()
    # 3 of 4 positions have a zero reactant -> l >= n - 1 -> unscorable.
    selected = exporter._select_ratio_vectors(
        disease_products=[2.0, 2.1, 2.2, 2.3],
        disease_reactants=[0.0, 0.0, 0.0, 10.0],
        control_products=[1.0, 1.1, 0.9, 1.0],
        control_reactants=[10.0, 10.0, 10.0, 10.0],
        paired=False,
    )
    assert selected is None
