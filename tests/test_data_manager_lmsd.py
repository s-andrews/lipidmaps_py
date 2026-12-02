import pytest

from lipidmaps.data.data_manager import DataManager
from lipidmaps.data.models.sample import QuantifiedLipid, LipidDataset
from lipidmaps.data.models.lmsd import LMSD


def test_fill_missing_lm_ids_uses_standardized_name(monkeypatch):
    q = QuantifiedLipid(input_name='Butyrylcarnitine', standardized_name='Butyrylcarnitine', values={})
    mgr = DataManager()
    mgr.dataset = LipidDataset(samples=[], lipids=[q])

    def fake_get(names):
        assert names == ['Butyrylcarnitine']
        return [{'input_name': 'Butyrylcarnitine', 'lm_id': 'LMFA07070054', 'matched_field': 'name'}]

    monkeypatch.setattr(LMSD, 'get_lm_ids_by_name', fake_get)

    updated = mgr.fill_missing_lm_ids_from_lmsd()
    assert updated == 1
    assert mgr.dataset.lipids[0].lm_id == 'LMFA07070054'


def test_fill_missing_lm_ids_falls_back_to_input_name(monkeypatch):
    q = QuantifiedLipid(input_name='Cholesterol', standardized_name=None, values={})
    mgr = DataManager()
    mgr.dataset = LipidDataset(samples=[], lipids=[q])

    def fake_get(names):
        assert names == ['Cholesterol']
        return [{'input_name': 'Cholesterol', 'lm_id': 'LMST01010001'}]

    monkeypatch.setattr(LMSD, 'get_lm_ids_by_name', fake_get)

    updated = mgr.fill_missing_lm_ids_from_lmsd()
    assert updated == 1
    assert mgr.dataset.lipids[0].lm_id == 'LMST01010001'


def test_fill_missing_lm_ids_does_not_overwrite_existing(monkeypatch):
    q1 = QuantifiedLipid(input_name='HasID', standardized_name='HasID', lm_id='EXIST', values={})
    q2 = QuantifiedLipid(input_name='NoID', standardized_name='NoID', values={})
    mgr = DataManager()
    mgr.dataset = LipidDataset(samples=[], lipids=[q1, q2])

    def fake_get(names):
        # only queried for the missing one
        assert names == ['NoID']
        return [{'input_name': 'NoID', 'lm_id': 'LMNO0001'}]

    monkeypatch.setattr(LMSD, 'get_lm_ids_by_name', fake_get)

    updated = mgr.fill_missing_lm_ids_from_lmsd()
    assert updated == 1
    assert mgr.dataset.lipids[0].lm_id == 'EXIST'
    assert mgr.dataset.lipids[1].lm_id == 'LMNO0001'


def test_fill_missing_lm_ids_handles_lmsd_error(monkeypatch):
    q = QuantifiedLipid(input_name='X', values={})
    mgr = DataManager()
    mgr.dataset = LipidDataset(samples=[], lipids=[q])

    def fake_get(names):
        return {'error': 'service unavailable'}

    monkeypatch.setattr(LMSD, 'get_lm_ids_by_name', fake_get)

    updated = mgr.fill_missing_lm_ids_from_lmsd()
    assert updated == 0
    assert mgr.dataset.lipids[0].lm_id is None


def test_fill_missing_lm_ids_also_sets_abbrevs(monkeypatch):
    q = QuantifiedLipid(input_name='Oleoyl-CoA', standardized_name='Oleoyl-CoA', values={})
    mgr = DataManager()
    mgr.dataset = LipidDataset(samples=[], lipids=[q])

    def fake_get(names):
        return [{'input_name': 'Oleoyl-CoA', 'lm_id': 'LMFA07050356', 'abbrev': 'CoA 18:1', 'abbrev_chains': None}]

    monkeypatch.setattr(LMSD, 'get_lm_ids_by_name', fake_get)

    assert mgr.fill_missing_lm_ids_from_lmsd() == 1
    lipid = mgr.dataset.lipids[0]
    assert lipid.lm_id == 'LMFA07050356'
    assert lipid.abbrev == 'CoA 18:1'
    assert lipid.abbrev_chains is None


def test_annotate_with_lmsd_details_sets_abbrevs():
    from lipidmaps.data.models.lmsd import LMSDResult

    pc = QuantifiedLipid(input_name='PC 16:0_18:1', lm_id='LMGP01010005', values={})
    fa = QuantifiedLipid(input_name='FA(16:0)', lm_id='LMFA01010001', values={})
    other = QuantifiedLipid(input_name='X', lm_id='LMXX0000', values={})
    mgr = DataManager()
    dataset = LipidDataset(samples=[], lipids=[pc, fa, other])
    molecules = [
        LMSDResult(lm_id='LMGP01010005', abbrev='PC 34:1', abbrev_chains='PC 16:0_18:1'),
        LMSDResult(lm_id='LMFA01010001', abbrev='FA 16:0', abbrev_chains=float('nan')),
    ]

    assert mgr.annotate_lipids_with_lmsd_details(dataset=dataset, molecules=molecules) == 2
    assert (pc.abbrev, pc.abbrev_chains) == ('PC 34:1', 'PC 16:0_18:1')
    assert (fa.abbrev, fa.abbrev_chains) == ('FA 16:0', None)  # NaN from TSV fallback ignored
    assert (other.abbrev, other.abbrev_chains) == (None, None)


def test_get_molecules_by_lm_id_sends_lmsd_ids(monkeypatch):
    import lipidmaps.data.models.lmsd as lmsd_module

    captured = {}

    class FakeResponse:
        status_code = 200
        text = ''
        def raise_for_status(self):
            pass
        def json(self):
            return [{'lm_id': 'LMFA01010001', 'abbrev': 'FA 16:0'}]

    def fake_post(url, json=None, timeout=None, **kwargs):
        captured['json'] = json
        return FakeResponse()

    monkeypatch.setattr(lmsd_module, 'post_with_retry', fake_post)

    results = LMSD.get_molecules_by_lm_id(['LMFA01010001'])
    assert captured['json'] == {'lmsd_ids': ['LMFA01010001']}
    assert results[0].abbrev == 'FA 16:0'
