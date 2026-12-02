"""Rows that are the same lipid written differently are merged and summed."""
from lipidmaps.data.data_manager import DataManager
from lipidmaps.data.biopan_exporter import BioPANExporter
from lipidmaps.data.models.sample import QuantifiedLipid, LipidDataset, SampleMetadata


def _lipid(name, s1, s2=None):
    values = {"s1": s1}
    if s2 is not None:
        values["s2"] = s2
    return QuantifiedLipid(input_name=name, values=values)


def test_spelling_variants_are_merged_and_summed():
    merged, dups = DataManager.merge_duplicate_lipids([
        _lipid("CE 20:4", 1.0, 2.0), _lipid("PC 34:1", 5.0, 5.0), _lipid("CE(20:4)", 10.0, 20.0), _lipid("ce(20:4)", 100.0),
    ])
    assert [l.input_name for l in merged] == ["CE 20:4", "PC 34:1"]
    assert merged[0].values == {"s1": 111.0, "s2": 22.0}  # missing s2 in the third row is skipped
    assert dups == {"CE 20:4": ["CE 20:4", "CE(20:4)", "ce(20:4)"]}


def test_exact_repeats_are_merged():
    merged, dups = DataManager.merge_duplicate_lipids([_lipid("PC 34:1", 1.0), _lipid("PC 34:1", 2.0)])
    assert len(merged) == 1 and merged[0].values == {"s1": 3.0}
    assert dups == {"PC 34:1": ["PC 34:1", "PC 34:1"]}


def test_distinct_lipids_are_not_merged():
    # RefMet maps both to "Cer 18:1;O2/16:0", but they are different lipids.
    merged, dups = DataManager.merge_duplicate_lipids([_lipid("dhCer(16:0)", 1.0), _lipid("Cer(16:0)", 2.0)])
    assert len(merged) == 2 and dups == {}


def test_msg1_lists_merged_spellings():
    ds = LipidDataset(samples=[SampleMetadata(sample_name="s1", group="g")], lipids=[_lipid("CE 20:4", 11.0)],
                      duplicate_lipids={"CE 20:4": ["CE 20:4", "CE(20:4)"], "PC 34:1": ["PC 34:1", "PC 34:1"]})
    assert BioPANExporter(dataset=ds).build_msg1(ds)["dup_lp"] == ["CE 20:4 / CE(20:4)", "PC 34:1"]


def test_process_csv_merges_spelling_variants(tmp_path):
    csv = tmp_path / "data.csv"
    csv.write_text("sample,a_1,a_2,b_1,b_2\nCE 20:4,1,2,3,4\nCE(20:4),10,20,30,40\nPC 34:1,1,1,1,1\n")
    ds = DataManager(use_refmet=False, use_headgroups=False, fetch_reactions=False).process_csv(csv)
    assert [l.input_name for l in ds.lipids] == ["CE 20:4", "PC 34:1"]
    assert ds.lipids[0].values == {"a_1": 11.0, "a_2": 22.0, "b_1": 33.0, "b_2": 44.0}
    assert ds.duplicate_lipids == {"CE 20:4": ["CE 20:4", "CE(20:4)"]}
