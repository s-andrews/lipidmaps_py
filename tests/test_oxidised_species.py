"""Oxidised species (';O' suffix) must not be read as their unmodified parent.

LMSD gives oxylipins and hydroxysterols a sum-composition abbreviation with an
oxygen suffix: PGD2 is 'FA 20:4;O3', 27-hydroxycholesterol 'ST 27:1;O2'. The
parser used to drop the suffix, so PGD2 parsed as FA 20:4. In the demo inputs
that let an oxylipin listed before a measured FA take its place in the BioPAN
lookup (oxylipin_demo.csv: 15S-hydroperoxy-PGE2 stood in for FA(20:4) and
PGJ2 for FA(20:5)) and built ELOVL/FADS edges between prostaglandins
(named_compound_demo.csv: PGF2alpha -> 11-dehydro-TXB2 as FADS1 20:3 -> 20:4).

These tests lock in:
1. the suffix is kept for sum-level, non-sphingolipid species and dropped
   for sphingolipids, where ';O2' counts the sphingoid base's hydroxyls;
2. the cached structure is re-parsed once RefMet / LMSD fill in names, so the
   result does not depend on when it was first read;
3. only unmodified FA count as measured FA, so a dataset whose only "FA" are
   oxylipins still gets FA / CoA pools generated from its lyso chains.
"""

from lipidmaps.data import BioPANPathwayExporter
from lipidmaps.data.models.sample import LipidDataset, QuantifiedLipid, SampleMetadata
from lipidmaps.data.utils.chain_parser import (
    generate_acyl_chains_from_lipids,
    infer_fa_from_lipids,
    parse_lipid,
)


# --- parser -------------------------------------------------------------------


def test_oxylipin_keeps_oxidation_suffix():
    pgd2 = parse_lipid("FA 20:4;O3")
    assert pgd2.headgroup == "FA"
    assert pgd2.chains[0].notation == "20:4;O3"
    assert pgd2.sum_composition == "20:4;O3"
    assert pgd2.full_name == "FA 20:4;O3"
    assert pgd2.chains[0] != parse_lipid("FA 20:4").chains[0]
    # Parenthesised input and RefMet's trailing '*' give the same structure.
    assert parse_lipid("FA(20:4;O3)").sum_composition == "20:4;O3"
    assert parse_lipid("FA 20:4;O3*").sum_composition == "20:4;O3"


def test_plain_fatty_acid_unchanged():
    fa = parse_lipid("FA 20:4")
    assert fa.chains[0].oxidation is None
    assert fa.sum_composition == "20:4"
    assert fa.full_name == "FA 20:4"


def test_hydroxy_acids_and_sterols_stay_distinct_from_parent():
    # ST003662.csv: 2-/3-hydroxybutyric acid are 'FA 4:0;O', not butyric acid.
    assert parse_lipid("FA 4:0;O").sum_composition == "4:0;O"
    # Cholesterol vs 27-hydroxycholesterol (oxylipin_demo.csv).
    assert parse_lipid("ST 27:1;O").sum_composition == "27:1;O"
    assert parse_lipid("ST 27:1;O2").sum_composition == "27:1;O2"
    # Hydroxyacylcarnitine vs acylcarnitine.
    assert parse_lipid("CAR 4:0;O").sum_composition != parse_lipid("CAR 4:0").sum_composition


def test_sphingolipid_base_hydroxyls_still_dropped():
    sm = parse_lipid("SM 34:1;O2")
    assert sm.sum_composition == "34:1"
    assert sm.chains[0].oxidation is None
    cer = parse_lipid("Cer 18:1;O2/12:0")
    assert [c.notation for c in cer.chains] == ["18:1", "12:0"]
    # Classes recognised as sphingolipids by LM ID (GM3, SPB) or name (GlcCer).
    for name in ("GM3 34:1;O2", "SPB 18:1;O2", "GlcCer 34:1;O2"):
        assert ";O" not in parse_lipid(name).sum_composition, name


def test_oxidised_lyso_chains_do_not_seed_fa_pools():
    assert infer_fa_from_lipids(["LPC 20:4;O", "LPC 18:1"]) == ["FA 18:1"]
    assert generate_acyl_chains_from_lipids(["LPC 20:4;O", "LPC 16:0"]) == ["16:0"]


# --- structure cache ----------------------------------------------------------


def test_structure_reparsed_when_lmsd_abbrev_arrives():
    """A structure read before LMSD annotation must not stick: PGD2's RefMet
    name parses to nothing, its LMSD abbrev to FA 20:4;O3."""
    lipid = QuantifiedLipid(input_name="PGD2", standardized_name="PGD2")
    assert not lipid.structure.chains
    lipid.abbrev = "FA 20:4;O3"
    assert lipid.structure.headgroup == "FA"
    assert lipid.structure.sum_composition == "20:4;O3"


def test_structure_cached_while_names_unchanged():
    lipid = QuantifiedLipid(input_name="FA(16:0)", standardized_name="Palmitic acid")
    assert lipid.structure is lipid.structure


# --- BioPAN exporter ----------------------------------------------------------

CASE = [f"case_{i}" for i in range(1, 5)]
CTRL = [f"ctrl_{i}" for i in range(1, 5)]


def _lipid(name, case, ctrl, standardized=None, abbrev=None):
    values = dict(zip(CASE, case))
    values.update(zip(CTRL, ctrl))
    lipid = QuantifiedLipid(input_name=name, standardized_name=standardized, values=values)
    lipid.abbrev = abbrev
    return lipid


def _dataset(lipids):
    samples = [SampleMetadata(sample_name=s, group="case") for s in CASE]
    samples += [SampleMetadata(sample_name=s, group="control") for s in CTRL]
    return LipidDataset(samples=samples, lipids=lipids)


def _oxylipin_before_fa_dataset():
    """Shape of oxylipin_demo.csv: oxylipins listed before the FA they derive
    from. RefMet has no name for 15S-hydroperoxy-PGE2, so only its LMSD abbrev
    describes it."""
    return _dataset([
        _lipid("15S-hydroperoxy-PGE2", [9, 9, 9, 9], [1, 1, 1, 1], abbrev="FA 20:4;O4"),
        _lipid("PGJ2", [50, 52, 51, 49], [5, 6, 5, 6], standardized="PGJ2", abbrev="FA 20:5;O2"),
        _lipid("FA(20:3)", [10, 11, 10, 9], [10, 10, 11, 10], standardized="Eicosatrienoic acid"),
        _lipid("FA(20:4)", [20, 21, 19, 20], [20, 19, 21, 20], standardized="Eicosatetraenoic acid"),
        _lipid("FA(20:5)", [3, 3, 4, 3], [3, 4, 3, 3], standardized="Eicosapentaenoic acid"),
    ])


def test_oxylipin_does_not_take_the_place_of_measured_fa():
    dataset = _oxylipin_before_fa_dataset()
    exporter = BioPANPathwayExporter(dataset=dataset)
    lookup = exporter._build_lipid_lookup(dataset)

    assert lookup["FA(20:4)"].input_name == "FA(20:4)"
    assert lookup["FA(20:5)"].input_name == "FA(20:5)"
    assert lookup["FA(20:4;O4)"].input_name == "15S-hydroperoxy-PGE2"
    index = exporter._measured_fa_index(lookup)
    assert lookup[index["fa20:4"]].input_name == "FA(20:4)"
    assert lookup[index["fa20:5"]].input_name == "FA(20:5)"


def test_fa_network_edges_scored_from_measured_fa_only():
    dataset = _oxylipin_before_fa_dataset()
    exporter = BioPANPathwayExporter(dataset=dataset)
    edges = exporter._fa_scored_edges("case", "control", "active", False, dataset)
    by_pair = {(e["source_label"], e["target_label"]): e for e in edges}

    lookup = exporter._build_lipid_lookup(dataset)
    expected = exporter._compute_ratio_zscore(
        exporter._sum_lipid_values(["FA(20:5)"], CASE, lookup),
        exporter._sum_lipid_values(["FA(20:4)"], CASE, lookup),
        exporter._sum_lipid_values(["FA(20:5)"], CTRL, lookup),
        exporter._sum_lipid_values(["FA(20:4)"], CTRL, lookup),
        alt=exporter._fa_alt("active"),
        paired=False,
    )
    edge = by_pair[("FA(20:4)", "FA(20:5)")]
    assert edge.get("score", edge.get("weight")) == expected


def test_oxylipins_alone_give_no_fa_network_edges():
    """Shape of named_compound_demo.csv: only prostaglandins, no plain FA."""
    dataset = _dataset([
        _lipid("PGF2alpha", [5, 5, 5, 5], [4, 4, 4, 4], standardized="PGF2alpha", abbrev="FA 20:3;O3"),
        _lipid("11-dehydro-TXB2", [2, 2, 2, 2], [1, 1, 1, 1], standardized="11-dehydro-TXB2", abbrev="FA 20:4;O4"),
        _lipid("PGA2", [7, 7, 7, 7], [6, 6, 6, 6], standardized="PGA2", abbrev="FA 20:5;O2"),
    ])
    exporter = BioPANPathwayExporter(dataset=dataset)
    assert exporter._fa_scored_edges("case", "control", "active", False, dataset) == []


def test_oxylipins_alone_do_not_block_generated_pools():
    """Oxylipins are not measured FA, so the lyso chains still generate the
    FA / CoA pools; the oxylipin is in neither."""
    dataset = _dataset([
        _lipid("PGD2", [5, 5, 5, 5], [4, 4, 4, 4], standardized="PGD2", abbrev="FA 20:4;O3"),
        _lipid("LPC(16:0)", [3, 3, 3, 3], [2, 2, 2, 2], standardized="LPC 16:0", abbrev="LPC 16:0"),
    ])
    exporter = BioPANPathwayExporter(dataset=dataset)
    _, fa_names, facoa_names = exporter._get_matching_inputs(dataset)
    assert fa_names == ["FA 16:0"]
    assert facoa_names == ["CoA 16:0"]
