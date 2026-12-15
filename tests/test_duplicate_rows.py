"""Duplicate rows are summed; rows that only share a structure are not.

A duplicate records the same compound twice: the same specific LM ID, or with
no LM ID the same RefMet name. A sum-composition row is not a duplicate of a
specific compound with the same chains: in oxylipin_demo.csv "FA(20:4)" is
RefMet "Eicosatetraenoic acid" (any 20:4 isomer) and "Arachidonic acid" is
LMFA01030001, so they stay apart. Where such rows share a structure label, the
label (used by the ELOVL/FADS network, whose nodes are sum compositions) reads
the sum-composition row; the specific compound is still reached by its name.
"""

from lipidmaps.data import BioPANPathwayExporter
from lipidmaps.data.models.sample import LipidDataset, QuantifiedLipid, SampleMetadata

CASE = [f"case_{i}" for i in range(1, 5)]
CTRL = [f"ctrl_{i}" for i in range(1, 5)]


def _lipid(name, case, ctrl, standardized=None, abbrev=None, lm_id=None):
    values = dict(zip(CASE, case))
    values.update(zip(CTRL, ctrl))
    lipid = QuantifiedLipid(input_name=name, standardized_name=standardized, values=values, lm_id=lm_id)
    lipid.abbrev = abbrev
    return lipid


def _dataset(lipids):
    samples = [SampleMetadata(sample_name=s, group="case") for s in CASE]
    samples += [SampleMetadata(sample_name=s, group="control") for s in CTRL]
    return LipidDataset(samples=samples, lipids=lipids)


def _arachidonic_and_sum_composition():
    """Shape of oxylipin_demo.csv: the specific compound listed first."""
    return _dataset([
        _lipid("FA(20:3)", [10, 11, 10, 9], [10, 10, 11, 10], standardized="Eicosatrienoic acid"),
        _lipid("Arachidonic acid", [1, 2, 3, 4], [5, 6, 7, 8], standardized="Arachidonic acid",
               abbrev="FA 20:4", lm_id="LMFA01030001"),
        _lipid("FA(20:4)", [10, 20, 30, 40], [50, 60, 70, 80], standardized="Eicosatetraenoic acid"),
    ])


def test_sum_composition_row_not_merged_with_specific_compound():
    dataset = _arachidonic_and_sum_composition()
    exporter = BioPANPathwayExporter(dataset=dataset)
    assert exporter._duplicate_groups(dataset.lipids) == []

    lookup = exporter._build_lipid_lookup(dataset)
    assert lookup["Arachidonic acid"].values["case_1"] == 1
    assert lookup["Eicosatetraenoic acid"].values["case_1"] == 10
    # The sum-composition label reads the sum-composition row.
    assert lookup["FA(20:4)"].input_name == "FA(20:4)"


def test_fa_network_reads_sum_composition_row():
    dataset = _arachidonic_and_sum_composition()
    exporter = BioPANPathwayExporter(dataset=dataset)
    edges = exporter._fa_scored_edges("case", "control", "active", False, dataset)
    edge = next(e for e in edges if (e["source_label"], e["target_label"]) == ("FA(20:3)", "FA(20:4)"))

    fa203, fa204 = dataset.lipids[0], dataset.lipids[2]
    expected = exporter._compute_ratio_zscore(
        [fa204.values[s] for s in CASE], [fa203.values[s] for s in CASE],
        [fa204.values[s] for s in CTRL], [fa203.values[s] for s in CTRL],
        alt=exporter._fa_alt("active"), paired=False,
    )
    assert edge.get("score", edge.get("weight")) == expected


def test_specific_compound_used_when_no_sum_composition_row():
    dataset = _dataset([
        _lipid("Arachidonic acid", [1, 2, 3, 4], [5, 6, 7, 8], standardized="Arachidonic acid",
               abbrev="FA 20:4", lm_id="LMFA01030001"),
    ])
    lookup = BioPANPathwayExporter(dataset=dataset)._build_lipid_lookup(dataset)
    assert lookup["FA(20:4)"].input_name == "Arachidonic acid"


def test_same_lm_id_twice_summed():
    dataset = _dataset([
        _lipid("Arachidonic acid", [1, 2, 3, 4], [5, 6, 7, 8], standardized="Arachidonic acid",
               abbrev="FA 20:4", lm_id="LMFA01030001"),
        _lipid("AA", [10, 20, 30, 40], [50, 60, 70, 80], standardized="Arachidonic acid",
               abbrev="FA 20:4", lm_id="LMFA01030001"),
    ])
    lookup = BioPANPathwayExporter(dataset=dataset)._build_lipid_lookup(dataset)
    expected = {"case_1": 11, "case_2": 22, "case_3": 33, "case_4": 44,
                "ctrl_1": 55, "ctrl_2": 66, "ctrl_3": 77, "ctrl_4": 88}
    for key in ("Arachidonic acid", "FA(20:4)"):
        assert lookup[key].values == expected, key
    # The input rows themselves are untouched.
    assert dataset.lipids[0].values["case_1"] == 1


def test_same_refmet_name_without_lm_id_summed():
    dataset = _dataset([
        _lipid("PC(34:1)", [1, 1, 1, 1], [2, 2, 2, 2], standardized="PC 34:1"),
        _lipid("PC 34:1", [3, 3, 3, 3], [4, 4, 4, 4], standardized="PC 34:1"),
    ])
    lookup = BioPANPathwayExporter(dataset=dataset)._build_lipid_lookup(dataset)
    assert lookup["PC 34:1"].values["case_1"] == 4
    assert lookup["PC(34:1)"].values["ctrl_1"] == 6


def test_isomers_with_different_lm_ids_not_summed():
    """PGD2 and PGE2 are both FA 20:4;O3 but different compounds."""
    dataset = _dataset([
        _lipid("PGD2", [1, 1, 1, 1], [1, 1, 1, 1], standardized="PGD2", abbrev="FA 20:4;O3", lm_id="LMFA03010004"),
        _lipid("PGE2", [5, 5, 5, 5], [5, 5, 5, 5], standardized="PGE2", abbrev="FA 20:4;O3", lm_id="LMFA03010003"),
    ])
    exporter = BioPANPathwayExporter(dataset=dataset)
    assert exporter._duplicate_groups(dataset.lipids) == []
    lookup = exporter._build_lipid_lookup(dataset)
    assert lookup["PGD2"].values["case_1"] == 1
    assert lookup["PGE2"].values["case_1"] == 5


def test_missing_values_ignored_when_summing():
    dataset = _dataset([
        _lipid("PC(34:1)", [1, None, float("nan"), None], [2, 2, 2, 2], standardized="PC 34:1"),
        _lipid("PC 34:1", [3, 3, None, None], [4, 4, 4, 4], standardized="PC 34:1"),
    ])
    values = BioPANPathwayExporter(dataset=dataset)._build_lipid_lookup(dataset)["PC 34:1"].values
    assert (values["case_1"], values["case_2"], values["case_4"]) == (4, 3, None)
    # A NaN with no other value in the sample is still missing.
    assert values["case_3"] is None
