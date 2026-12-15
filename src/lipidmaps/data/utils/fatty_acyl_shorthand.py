"""LIPID MAPS shorthand names for fatty acids and acyl-CoAs.

RefMet standardizes fatty acyls to common names ("Oleic acid", "Octadecenoic
acid", "Oleoyl-CoA"). After RefMet (whose result is kept unchanged in
``standardized_name``) each plain fatty acid and acyl-CoA gets its LIPID MAPS
shorthand in ``shorthand_name`` ("FA 18:1", "CoA 18:1"), which is what BioPAN
shows. Oxidised species (oxylipins such as PGD2, hydroxy acids) keep their own
names: their shorthand ("FA 20:4;O3") would not tell isomers apart.

When different compounds in one dataset would get the same shorthand, the
sum-composition row keeps it and each specific compound is named alongside:
"FA 20:4" (RefMet "Eicosatetraenoic acid", any 20:4) and
"FA 20:4 (Arachidonic acid)".
"""

from typing import Any, Dict, List, Optional, Sequence, Tuple


def lipid_identity_key(lipid: Any) -> Optional[Tuple[str, str]]:
    """What a row records: its specific LM ID, or else its RefMet name (input
    name when RefMet gave none). Rows with equal keys record the same compound."""
    lm_id = (getattr(lipid, "lm_id", None) or "").strip()
    if lm_id:
        return ("lm_id", lm_id.upper())
    name = (getattr(lipid, "standardized_name", None) or getattr(lipid, "input_name", None) or "").strip()
    return ("name", name.lower()) if name else None


def fatty_acyl_shorthand(lipid: Any) -> Optional[str]:
    """'FA x:y' / 'CoA x:y' for a plain fatty acid or acyl-CoA, else None.

    The chain comes from the lipid's structure, which falls back from the
    RefMet name to LMSD's abbreviation and the input name, so "Oleic acid"
    (abbrev "FA 18:1") and "FA(18:1)" both give "FA 18:1".
    """
    try:
        structure = lipid.structure
    except Exception:
        return None
    if structure is None or getattr(structure, "backbone", None) is not None:
        return None
    chains = getattr(structure, "chains", None) or []
    if len(chains) != 1:
        return None
    chain = chains[0]
    if chain.oxidation or chain.modifier:
        return None
    prefixes = {"FA": "FA", "acyl CoA": "CoA"}
    prefix = prefixes.get(structure.headgroup)
    if prefix is None:
        return None
    return f"{prefix} {chain.carbons}:{chain.double_bonds}"


def assign_fatty_acyl_shorthand(lipids: Sequence[Any]) -> int:
    """Set ``shorthand_name`` on every plain fatty acid / acyl-CoA in a dataset.

    Re-running is safe: every lipid's shorthand is recomputed. Returns the
    number of lipids given a shorthand name.
    """
    by_shorthand: Dict[str, List[Any]] = {}
    for lipid in lipids:
        if hasattr(lipid, "shorthand_name"):
            lipid.shorthand_name = None
        shorthand = fatty_acyl_shorthand(lipid)
        if shorthand:
            by_shorthand.setdefault(shorthand, []).append(lipid)

    for shorthand, rows in by_shorthand.items():
        identities: Dict[Optional[Tuple[str, str]], List[Any]] = {}
        for lipid in rows:
            identities.setdefault(lipid_identity_key(lipid), []).append(lipid)
        if len(identities) == 1:
            for lipid in rows:
                lipid.shorthand_name = shorthand
            continue
        # Different compounds share the shorthand. A single row without a
        # specific LM ID is the sum composition and keeps the plain shorthand;
        # every other compound is named alongside it.
        unidentified = [key for key in identities if key is None or key[0] == "name"]
        plain_key = unidentified[0] if len(unidentified) == 1 else None
        for key, members in identities.items():
            for lipid in members:
                if key == plain_key:
                    lipid.shorthand_name = shorthand
                    continue
                name = (getattr(lipid, "standardized_name", None) or lipid.input_name or "").strip()
                lipid.shorthand_name = f"{shorthand} ({name})" if name and name != shorthand else shorthand
    return sum(len(rows) for rows in by_shorthand.values())
