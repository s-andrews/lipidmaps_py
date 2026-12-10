from lipidmaps.data.utils.chain_parser import (
    generate_acyl_chains_from_lipids,
    infer_fa_from_lipids,
    parse_lipid,
)


def test_parse_plasmalogen_pc_headgroup_from_inline_name():
    structure = parse_lipid("PC P-16:0_16:1")

    assert structure.headgroup == "PC P-"
    assert structure.linkage_type == "ether_vinyl"
    assert [chain.modifier for chain in structure.chains] == [None, None]
    assert [(chain.carbons, chain.double_bonds) for chain in structure.chains] == [(16, 0), (16, 1)]


def test_parse_plasmalogen_pe_headgroup_from_inline_name():
    structure = parse_lipid("PE P-18:0_20:4")

    assert structure.headgroup == "PE P-"
    assert structure.linkage_type == "ether_vinyl"
    assert [(chain.carbons, chain.double_bonds) for chain in structure.chains] == [(18, 0), (20, 4)]


def test_infer_fa_includes_mono_acyl_by_default():
    # Full-structure chains plus the single chain of a sum-level lyso species.
    result = infer_fa_from_lipids(["PC 16:0_18:1", "LPI 18:0"])
    assert "FA 16:0" in result and "FA 18:1" in result
    assert "FA 18:0" in result  # from the mono-acyl LPI


def test_infer_fa_excludes_mono_acyl_when_disabled():
    # Mono-acyl (lyso) species no longer contribute; full-structure chains do.
    result = infer_fa_from_lipids(["PC 16:0_18:1", "LPI 18:0"], include_mono_acyl=False)
    assert "FA 16:0" in result and "FA 18:1" in result
    assert "FA 18:0" not in result


def test_double_bond_positions_do_not_hide_chains():
    # RefMet keeps the positions; the "(5Z,...)" group used to be taken as the
    # structure, so the totals came out 0:0 and the species formed no pairs.
    parsed = parse_lipid("PC 18:0/20:4(5Z,8Z,11Z,14Z)")
    assert parsed.headgroup == "PC"
    assert [c.notation for c in parsed.chains] == ["18:0", "20:4"]
    assert (parsed.total_carbons, parsed.total_double_bonds) == (38, 4)
    assert parsed.input_name == "PC 18:0/20:4(5Z,8Z,11Z,14Z)"


def test_double_bond_positions_inside_wrapped_name():
    parsed = parse_lipid("DG(16:0/20:1(11Z))")
    assert [c.notation for c in parsed.chains] == ["16:0", "20:1"]
    assert (parsed.total_carbons, parsed.total_double_bonds) == (36, 1)


def test_wrapped_sum_composition_unchanged():
    parsed = parse_lipid("PC(34:1)")
    assert parsed.headgroup == "PC"
    assert (parsed.total_carbons, parsed.total_double_bonds) == (34, 1)


def test_generate_acyl_chains_uses_only_listed_classes():
    """Only LPA, LPC, LPE, LPI, LPS, LPG, CE, Cer, dhCer, SM and dhSM give chains."""
    names = [
        "LPA 16:0", "LPC 18:1", "LPE 20:4", "LPI 18:0", "LPS 22:6", "LPG 16:1",
        "CE 18:2",
        "MG 14:0",            # not listed
        "PC 15:0_17:0",       # full structure, not listed
        "LPC O-24:0",         # ether lyso, separate class
        "HexCer 18:1;O2/23:0",  # not listed
    ]
    assert generate_acyl_chains_from_lipids(names) == [
        "16:0", "18:1", "20:4", "18:0", "22:6", "16:1", "18:2",
    ]


def test_generate_acyl_chains_takes_sphingolipid_n_acyl_chain():
    names = [
        "Cer 18:1;O2/12:0",   # N-acyl 12:0, base 18:1 skipped
        "SM 18:1;O2/26:2",
        "Cer 18:0;O2/24:0",   # dihydro form, annotated
        "Cer(14:1)",          # legacy notation: N-acyl chain
        "dhCer(25:0)",
        "dhSM(21:0)",
        "SM 34:1;O2",         # sum includes the base: no chain
        "LPC 19:0/0:0",       # 0:0 placeholder ignored
    ]
    assert generate_acyl_chains_from_lipids(names) == [
        "12:0", "26:2", "24:0", "14:1", "25:0", "21:0", "19:0",
    ]
