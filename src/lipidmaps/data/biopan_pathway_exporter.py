import fcntl
import json
import logging
import math
import re
from collections import OrderedDict
from pathlib import Path
from typing import Any, ClassVar, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

import numpy as np
from pydantic import ConfigDict, Field, PrivateAttr
from scipy import stats
from scipy.special import ndtri, stdtr

from .matching import match_pathway_reactions
from .models.base import LipidmapsBaseModel
from .models.reaction import ReactionData
from .models.sample import LipidDataset, QuantifiedLipid
from .models.species_reaction import ClassReaction, CompoundRequirement, PathwayReactionSet, ReactionMatchResult, ReactionType, SpeciesReactionPair
from .models.uniprot import UniProtRheaClient
from .utils.chain_parser import (
    extract_fa_from_reactions,
    generate_acyl_chains_from_lipids,
    get_common_fa_names,
    infer_fa_from_lipids,
    parse_lipid,
)
from .utils.fa_reactions import get_fa_reactions
from .utils.fatty_acyl_shorthand import lipid_identity_key
from .utils.lipid_categories import category_for, category_sort_key
from .utils.headgroups import lipidmaps_headgroups, lm_id_to_headgroup


logger = logging.getLogger(__name__)


class BioPANPathwayExporter(LipidmapsBaseModel):
    """Build reaction graph, table, and edge-detail assets from a dataset."""

    COMPARISON_BUNDLE_NAME: ClassVar[str] = "comparison_bundle.json"
    EDGE_DETAILS_BUNDLE_NAME: ClassVar[str] = "edge_details_bundle.json"
    # Reaction match set is comparison-independent (it depends only on the
    # dataset), so it is cached under the session config dir and reused across
    # interest/control changes instead of being recomputed each time.
    MATCH_SET_CACHE_NAME: ClassVar[str] = "reaction_match_set.json"
    # Bumped whenever the species pairing rules change, so a match set cached by
    # an earlier version is rebuilt instead of silently reused.
    # 2: measured FA/FaCoA detected from input names; FA-release pool limited to
    #    processed FA; FA-release pairs consumed greedily in dataset order.
    # 3: no greedy consumption unless legacy_substrate_consumption is on.
    # 4: legacy consumption walks reactants in input-row order (was carbons/DB).
    # 5: full-structure FaCoA addition requires the product to carry the added
    #    chain (LPC 16:0 -> PC 17:0_17:1 no longer matches).
    # 6: no FaCoA measured -> every measured FA seeds its CoA; FA-release pool is
    #    all measured unmodified FA (processed-FA filter only in legacy mode).
    # 7: oxidised species keep their ';O' suffix (PGD2 is FA(20:4;O3), not
    #    FA(20:4)); only unmodified FA count as measured FA.
    # 8: specific FA / acyl-CoA with a generic LM ID are named-compound
    #    endpoints again (Arachidonic acid -> PGG2 / 12S-HETE).
    MATCH_SET_PAIRING_VERSION: ClassVar[int] = 8

    # Sphingolipid backbone classes whose base + N-acyl chain pass through
    # multi-substrate reactions (e.g. SM synthase) unchanged, so a same-structure
    # backbone edge (Cer->SM, dhCer->dhSM) can be derived from them.
    SPHINGO_BACKBONE_CLASSES: ClassVar[frozenset] = frozenset({"Cer", "dhCer", "SM", "dhSM"})
    # Reaction types legacy pairs with greedy substrate consumption
    # (get_reaction_fa_coa); used by --legacy-substrate-consumption.
    LEGACY_CONSUMED_REACTION_TYPES: ClassVar[frozenset] = frozenset({
        ReactionType.FA_RELEASE,
        ReactionType.FACOA_ADDITION,
    })

    dataset: Optional[Any] = Field(default=None)
    class_reactions: Optional[List[Any]] = Field(default=None)
    # When True, reproduce the legacy greedy substrate-consumption
    # (get_reaction_fa_coa in lib_parse_data.r) for both FA-release and
    # FaCoA-addition reactions: for each sum-composition class reaction each
    # product is assigned to a single reactant (reactants walked in input-file
    # row order, as legacy r_match is) and reactants left with no products are
    # dropped.
    # Off by default: no reaction is consumed and every connected pair is kept.
    legacy_substrate_consumption: bool = Field(default=False)
    # When True (the default) and the dataset has measured FaCoA, the acyl-CoA
    # pool is the measured CoA *plus* one CoA per measured (unmodified) FA, so
    # every FA a lipase can release can also be added back by an acyltransferase
    # (DG <-> TG, LPC <-> PC become symmetric). Chain-parsed / reaction-derived
    # CoA are not added. With no measured FaCoA the pool already includes the
    # FA-derived CoA, so the flag changes nothing there. Set False to use the
    # measured CoA alone (strict legacy behaviour).
    facoa_from_measured_fa: bool = Field(default=True)

    model_config = ConfigDict(arbitrary_types_allowed=True)

    _edge_cache: Dict[Tuple[Any, ...], List[Dict[str, Any]]] = PrivateAttr(default_factory=dict)
    _reaction_table_cache: Dict[Tuple[Any, ...], Dict[str, Any]] = PrivateAttr(default_factory=dict)
    _pathway_table_cache: Dict[Tuple[Any, ...], Dict[str, Any]] = PrivateAttr(default_factory=dict)
    _uniprot_gene_lookup: Dict[str, List[str]] = PrivateAttr(default_factory=dict)
    # Duplicate-row groups already reported, so the lookup (built once per view)
    # logs each summed group once.
    _reported_duplicates: set = PrivateAttr(default_factory=set)
    # gene symbol -> UniProt accession, used by the frontend to link each gene to
    # its UniProt entry page. Populated from the API-provided genes and (on the
    # fallback path) from the live UniProt lookup.
    _gene_uniprot_lookup: Dict[str, str] = PrivateAttr(default_factory=dict)
    # gene symbol -> ordered list of taxonomy ids (as strings). Used by the
    # frontend to flag human genes (9606) and show the taxonomy on hover.
    _gene_taxonomy_lookup: Dict[str, List[str]] = PrivateAttr(default_factory=dict)
    # gene symbol -> ordered list of taxonomy names (scientific/common name from
    # ncbi_taxonomy). Used by the frontend for the gene hover tooltip.
    _gene_taxonomy_name_lookup: Dict[str, List[str]] = PrivateAttr(default_factory=dict)
    _uniprot_client: UniProtRheaClient = PrivateAttr(default_factory=UniProtRheaClient)
    # Set after the first failed live UniProt lookup so the rest of the run skips
    # UniProt instead of waiting for a timeout on every reaction.
    _uniprot_unavailable: bool = PrivateAttr(default=False)

    def _get_dataset(self, dataset: Optional[LipidDataset] = None) -> LipidDataset:
        resolved_dataset = dataset or self.dataset
        if resolved_dataset is None:
            raise ValueError("BioPAN pathway export requires a populated dataset")
        return resolved_dataset

    @staticmethod
    def _get_output_dir(output_path: Union[str, Path]) -> Path:
        output_dir = Path(output_path)
        if output_dir.name != "biopan":
            output_dir = output_dir / "biopan"
        output_dir.mkdir(parents=True, exist_ok=True)
        return output_dir

    @staticmethod
    def _paired_suffix(paired: bool) -> str:
        return "paired" if paired else "notpaired"

    @staticmethod
    def _safe_node_id(value: str) -> str:
        return re.sub(r"[^A-Za-z0-9]+", "", value).lower()

    @staticmethod
    def _safe_edge_id(source: str, target: str) -> str:
        return re.sub(r"[^A-Za-z0-9]+", "", f"{source}{target}").upper()

    @staticmethod
    def _node_shape(label: Any, lm_id: Any) -> str:
        """Cytoscape node shape for a lipid node, matching the graph legend.

        Fatty acids render as triangles and sphingolipids as squares
        (``rectangle``); everything else (glycerolipids and
        glycerophospholipids) keeps the default ellipse. The lipid category is
        taken from the LM ID category code (e.g. ``LMSP...`` -> ``SP``) when a
        node has one (class level), otherwise from the headgroup parsed off the
        node label (species level).
        """

        lm = str(lm_id or "").strip().upper()
        category = ""
        if lm.startswith("LM") and len(lm) >= 4:
            category = lm[2:4]
        else:
            text = str(label or "").strip()
            match = re.match(r"^([A-Za-z0-9\- ]+?)(?:\(|\s|$)", text)
            headgroup = match.group(1).strip() if match else text
            lm_ids = lipidmaps_headgroups.get(headgroup)
            if lm_ids and lm_ids[0]:
                category = lm_ids[0][2:4].upper()

        if category == "FA":
            return "triangle"
        if category == "SP":
            return "rectangle"
        return "ellipse"

    @staticmethod
    def _structure_label(value: Any) -> str:
        if value is None:
            return ""
        headgroup = getattr(value, "headgroup", None)
        if not headgroup:
            return str(value)
        if getattr(value, "backbone", None) and getattr(value, "chains", None):
            chain_text = "/".join(str(chain) for chain in value.chains)
            return f"{headgroup}({value.backbone}/{chain_text})"
        if getattr(value, "chains", None) and getattr(value, "level", None) and str(value.level).lower().endswith("full"):
            chain_text = "_".join(str(chain) for chain in value.chains)
            return f"{headgroup}({chain_text})"
        if getattr(value, "total_carbons", None) is not None and getattr(value, "total_double_bonds", None) is not None:
            # sum_composition keeps an oxidation suffix ("FA(20:4;O3)" for PGD2),
            # so an oxylipin never shares a label (and lookup entry) with its
            # parent fatty acid.
            composition = getattr(value, "sum_composition", None) or (
                f"{value.total_carbons}:{value.total_double_bonds}"
            )
            return f"{headgroup}({composition})"
        return str(value)

    @staticmethod
    def _get_lipid_display_name(lipid: QuantifiedLipid) -> str:
        # Fatty acids / acyl-CoAs show their LIPID MAPS shorthand ("FA 18:1"
        # rather than RefMet's "Oleic acid"); see fatty_acyl_shorthand.py.
        if getattr(lipid, "shorthand_name", None):
            return lipid.shorthand_name
        if getattr(lipid, "standardized_name", None):
            return lipid.standardized_name
        if lipid.input_name:
            return lipid.input_name
        structure = getattr(lipid, "structure", None)
        return BioPANPathwayExporter._structure_label(structure)

    def _display_name_for_structure(
        self,
        structure: Any,
        lipid_lookup: Dict[str, QuantifiedLipid],
    ) -> str:
        # A matched pair's structure was parsed from a display name, so that name
        # finds its own row. It must come first: names that do not parse to
        # their own species ("PGD2" -> "PGD2(0:0)", "FA 20:4 (Arachidonic acid)"
        # -> "FA(0:0)") would otherwise miss or hit another row via the label.
        own_name = getattr(structure, "input_name", None)
        if own_name and own_name in lipid_lookup:
            return self._get_lipid_display_name(lipid_lookup[own_name])
        structure_label = self._structure_label(structure)
        lipid = lipid_lookup.get(structure_label)
        if lipid is not None:
            return self._get_lipid_display_name(lipid)
        return structure_label

    def _build_lipid_lookup(self, dataset: LipidDataset) -> Dict[str, QuantifiedLipid]:
        """Map display names and structure labels to the measured lipid.

        Rows that record the same compound are summed into one entry (see
        ``_duplicate_groups``). Rows that only share a structure stay apart: a
        sum-composition row such as "FA(20:4)" (RefMet "Eicosatetraenoic acid",
        any 20:4 isomer) is not assumed to duplicate "Arachidonic acid".

        Display names map to their own row. A structure label shared by
        several rows maps to the sum-composition row (one without a specific
        LM ID) when there is one, since a label such as FA(20:4) is itself a
        sum composition; otherwise to the first row. So the ELOVL/FADS network
        reads FA(20:4) while the named-compound edges still reach "Arachidonic
        acid" through its LM ID and name.
        """
        merged: Dict[int, QuantifiedLipid] = {}
        for group in self._duplicate_groups(dataset.lipids):
            combined = self._sum_duplicate_rows(group)
            for lipid in group:
                merged[id(lipid)] = combined

        lookup: Dict[str, QuantifiedLipid] = {}
        by_label: Dict[str, List[QuantifiedLipid]] = {}
        for lipid in dataset.lipids:
            entry = merged.get(id(lipid), lipid)
            display_name = self._get_lipid_display_name(lipid)
            if display_name:
                lookup.setdefault(display_name, entry)
            structure_label = self._structure_label(getattr(lipid, "structure", None))
            if structure_label:
                entries = by_label.setdefault(structure_label, [])
                if not any(existing is entry for existing in entries):
                    entries.append(entry)
        for label, entries in by_label.items():
            sum_level = [entry for entry in entries if not (getattr(entry, "lm_id", None) or "").strip()]
            lookup.setdefault(label, (sum_level or entries)[0])
        return lookup

    @staticmethod
    def _identity_key(lipid: QuantifiedLipid) -> Optional[Tuple[str, str]]:
        """What a row records; rows with equal keys are duplicates. Shared with
        the shorthand naming so both agree on what counts as one compound."""
        return lipid_identity_key(lipid)

    def _duplicate_groups(self, lipids: Sequence[QuantifiedLipid]) -> List[List[QuantifiedLipid]]:
        """Groups of two or more rows that record the same compound.

        Duplicates share a specific LM ID (Arachidonic acid entered twice) or,
        without one, a RefMet name ("PC(34:1)" and "PC 34:1", both RefMet
        "PC 34:1"). Rows that only share a structure are not duplicates: a
        sum-composition FA(20:4) may hold any 20:4 isomer, and PGD2 / PGE2 are
        different compounds with the same sum composition.
        """
        by_key: Dict[Tuple[str, str], List[QuantifiedLipid]] = {}
        for lipid in lipids:
            key = self._identity_key(lipid)
            if key is not None:
                by_key.setdefault(key, []).append(lipid)
        groups = [rows for rows in by_key.values() if len(rows) > 1]

        for group in groups:
            names = tuple((lipid.input_name or "").strip() for lipid in group)
            if names not in self._reported_duplicates:
                self._reported_duplicates.add(names)
                logger.info("Summing %d rows recording the same compound: %s", len(group), ", ".join(names))
        return groups

    @staticmethod
    def _sum_duplicate_rows(group: Sequence[QuantifiedLipid]) -> QuantifiedLipid:
        """One lipid carrying the first row's identity and, per sample, the sum
        of the rows' finite values (missing when no row has one)."""
        samples: List[str] = []
        for lipid in group:
            for sample in lipid.values:
                if sample not in samples:
                    samples.append(sample)
        values: Dict[str, Optional[float]] = {}
        for sample in samples:
            present = [
                float(value)
                for value in (lipid.values.get(sample) for lipid in group)
                if value is not None and math.isfinite(float(value))
            ]
            values[sample] = sum(present) if present else None
        return group[0].model_copy(update={"values": values})

    @staticmethod
    def _entry_value(entry: Any, key: str) -> Any:
        if isinstance(entry, dict):
            return entry.get(key)
        return getattr(entry, key, None)

    def _get_reaction_gene_symbols(self, reaction: ReactionData) -> List[str]:
        """Return the ordered, de-duplicated gene symbols for a reaction.

        The reactions API now serves genes (with their UniProt accession) from a
        ready table, so those are used first and no network call is made. The
        live UniProt lookup (keyed by rhea_id) is kept only as a fallback for
        reactions the API has no genes for yet. As a side effect, the gene
        symbol -> UniProt accession map is populated for the frontend links.
        """

        ordered: List[str] = []
        seen = set()

        def add(symbol: Any, accession: Any = None, taxonomy: Any = None, taxonomy_name: Any = None) -> None:
            text = str(symbol).strip() if symbol is not None else ""
            if not text:
                return
            if text not in seen:
                ordered.append(text)
                seen.add(text)
            acc = str(accession).strip() if accession else ""
            if acc:
                self._gene_uniprot_lookup.setdefault(text, acc)
            self._record_gene_taxonomy(text, taxonomy)
            self._record_gene_taxonomy_name(text, taxonomy_name)

        # 1. Prefer the genes provided by the reactions API (no network call).
        for entry in getattr(reaction, "genes", []) or []:
            symbol = None
            for key in (
                "gene_symbol",
                "gene_name",
                "gene",
                "symbol",
                "name",
                "predicted_gene_symbol",
                "predicted_gene",
                "predicted_symbol",
            ):
                value = self._entry_value(entry, key)
                if value:
                    symbol = value
                    break
            accession = None
            for key in ("uniprot_id", "accession", "uniprot", "uniprot_accession"):
                value = self._entry_value(entry, key)
                if value:
                    accession = value
                    break
            taxonomy = None
            for key in ("taxonomy_id", "taxonomy", "organism_id", "taxon_id"):
                value = self._entry_value(entry, key)
                if value:
                    taxonomy = value
                    break
            taxonomy_name = None
            for key in ("scientific_name", "common_name", "organism_name"):
                value = self._entry_value(entry, key)
                if value:
                    taxonomy_name = value
                    break
            if symbol:
                add(symbol, accession, taxonomy, taxonomy_name)

        for entry in getattr(reaction, "proteins", []) or []:
            for key in (
                "gene_symbol",
                "gene_name",
                "gene",
                "symbol",
                "protein_gene_name",
                "protein_gene_symbol",
                "predicted_gene_symbol",
                "predicted_gene",
                "predicted_symbol",
            ):
                value = self._entry_value(entry, key)
                if value:
                    add(value)
                    break

        if ordered:
            return ordered

        # 2. Fallback: the API has no genes for this reaction yet, so fetch them
        # live from UniProt via the rhea_id (and record their accessions).
        for rhea_id in reaction.list_rhea_ids():
            genes = self._uniprot_gene_lookup.get(rhea_id)
            if genes is None:
                if self._uniprot_unavailable:
                    continue
                try:
                    records = self._uniprot_client.fetch_gene_records(rhea_id)
                except Exception as exc:  # noqa: BLE001 - any UniProt problem is non-fatal
                    # Genes are display labels only; an unreachable, slow or
                    # misbehaving UniProt must not abort the pathway analysis.
                    # Not cached, so a later run fetches them once UniProt works.
                    logger.warning(
                        "UniProt gene lookup failed for rhea:%s (%s); continuing without "
                        "live UniProt genes for the rest of this run",
                        rhea_id,
                        exc.__class__.__name__,
                    )
                    self._uniprot_unavailable = True
                    continue
                genes = []
                for record in records:
                    symbol = record.gene_primary.strip()
                    if not symbol:
                        continue
                    if symbol not in genes:
                        genes.append(symbol)
                    if record.accession.strip():
                        self._gene_uniprot_lookup.setdefault(symbol, record.accession.strip())
                    self._record_gene_taxonomy(symbol, record.organism_id)
                    self._record_gene_taxonomy_name(symbol, record.organism_name)
                self._uniprot_gene_lookup[rhea_id] = genes
            for symbol in genes:
                add(symbol, self._gene_uniprot_lookup.get(symbol))

        return ordered

    def _record_gene_taxonomy(self, symbol: str, taxonomy: Any) -> None:
        """Record a taxonomy id for a gene symbol (deduplicated, ordered)."""
        taxonomy_id = str(taxonomy).strip() if taxonomy not in (None, "") else ""
        if not symbol or not taxonomy_id:
            return
        bucket = self._gene_taxonomy_lookup.setdefault(symbol, [])
        if taxonomy_id not in bucket:
            bucket.append(taxonomy_id)

    def _record_gene_taxonomy_name(self, symbol: str, taxonomy_name: Any) -> None:
        """Record a taxonomy name for a gene symbol (deduplicated, ordered)."""
        name = str(taxonomy_name).strip() if taxonomy_name not in (None, "") else ""
        if not symbol or not name:
            return
        bucket = self._gene_taxonomy_name_lookup.setdefault(symbol, [])
        if name not in bucket:
            bucket.append(name)

    def _component_headgroup(self, component: Any) -> Optional[str]:
        if component is None:
            return None
        explicit_headgroup = getattr(component, "compound_headgroup", None)
        if explicit_headgroup:
            return explicit_headgroup
        for lm_key in ("compound_generic_lm_id", "compound_lm_id"):
            lm_id = getattr(component, lm_key, None)
            if lm_id and lm_id in lm_id_to_headgroup:
                return lm_id_to_headgroup[lm_id]
        for name_key in ("compound_abbrev", "compound_name"):
            value = getattr(component, name_key, None)
            if value:
                text = str(value).strip()
                if text.lower().startswith("coa") or "facoa" in text.lower():
                    return "acyl CoA"
                if text.startswith("FA(") or text.startswith("FA "):
                    return "FA"
                match = re.match(r"^([A-Za-z0-9\- ]+?)(?:\(|\s|$)", text)
                if match:
                    return match.group(1).strip()
        return None

    def _component_node(self, component: Any, measured_by_lm_id: Dict[str, str]) -> Tuple[Optional[str], Optional[str]]:
        """Resolve a reaction component to its pathway-node class and lm_id.

        A specific measured compound with no generic form is keyed by its
        measured display name (so it joins the measured species) and carries its
        lm_id for node shape/links; everything else keeps its generic headgroup.
        """
        lm_id = getattr(component, "compound_lm_id", None)
        if lm_id and lm_id in measured_by_lm_id:
            return measured_by_lm_id[lm_id], lm_id
        return self._component_headgroup(component), None

    def _infer_compound_requirement(self, reaction: ReactionData) -> Tuple[CompoundRequirement, bool]:
        reactant_headgroups = {self._component_headgroup(component) for component in reaction.reactants}
        product_headgroups = {self._component_headgroup(component) for component in reaction.products}
        if "acyl CoA" in reactant_headgroups:
            return CompoundRequirement.FACOA, True
        if "FA" in product_headgroups:
            return CompoundRequirement.FA, False
        return CompoundRequirement.NONE, False

    FATTY_ACYL_HEADGROUPS: ClassVar[Set[str]] = {"FA", "acyl CoA"}

    @classmethod
    def _is_fatty_acyl_lipid(cls, lipid: QuantifiedLipid) -> bool:
        """A measured plain fatty acid or acyl-CoA (by parsed headgroup, or by
        an LMSD fatty-acid generic ID LMFA01...)."""
        if (getattr(lipid, "generic_lm_id", None) or "").upper().startswith("LMFA01"):
            return True
        try:
            structure = lipid.structure
        except Exception:
            return False
        return getattr(structure, "headgroup", None) in cls.FATTY_ACYL_HEADGROUPS

    def _named_pass_would_hide_class_edge(
        self,
        reaction: ReactionData,
        named_reactant: Any,
        named_product: Any,
        fatty_acyl_lm_ids: Set[str],
    ) -> bool:
        """Whether a named edge through a fatty acyl would replace a class edge.

        Fatty acyls admitted despite a generic ID can also be the released FA /
        added acyl-CoA of a class reaction (PC -> LPC + FA 16:0). If the
        reaction has any other lipid component, the class path owns it.
        """
        named = {named_reactant.compound_lm_id, named_product.compound_lm_id}
        if not named & fatty_acyl_lm_ids:
            return False
        for component in list(reaction.reactants) + list(reaction.products):
            if getattr(component, "compound_lm_id", None) in named:
                continue
            if self._component_headgroup(component) not in {None} | self.FATTY_ACYL_HEADGROUPS:
                return True
        return False

    def _extract_class_reactions(self, dataset: LipidDataset) -> Tuple[List[ClassReaction], Dict[str, List[ReactionData]]]:
        if self.class_reactions:
            empty_lookup = {reaction.reaction_key.lower(): [] for reaction in self.class_reactions}
            return self.class_reactions, empty_lookup

        reaction_lookup: Dict[str, List[ReactionData]] = {}
        reaction_map: Dict[str, ClassReaction] = {}

        def register(reaction, reactant_class, product_class, compound_require, acyl_add,
                     named_compound=False, reactant_lm_id=None, product_lm_id=None):
            key = f"{reactant_class},{product_class}".lower()
            if key not in reaction_map:
                reaction_map[key] = ClassReaction(
                    reactant_class=reactant_class,
                    product_class=product_class,
                    reaction_class=category_for(reactant_class),
                    compound_require=compound_require,
                    acyl_add=acyl_add,
                    genes=self._get_reaction_gene_symbols(reaction),
                    named_compound=named_compound,
                    reactant_lm_id=reactant_lm_id,
                    product_lm_id=product_lm_id,
                )
            else:
                merged = reaction_map[key].genes + self._get_reaction_gene_symbols(reaction)
                seen = set()
                reaction_map[key].genes = [gene for gene in merged if gene and not (gene in seen or seen.add(gene))]
            # Named-compound (sterol) reactions are described at the molecular-
            # species level; mirror that in the flag for downstream use.
            reaction_map[key].is_molspecies = (
                reaction_map[key].reaction_type == ReactionType.NAMED_COMPOUND
            )
            reaction_lookup.setdefault(key, []).append(reaction)

        # Specific measured compounds that have no generic (class) form: sterol
        # intermediates, oxylipins, etc. Their reactions are described purely at
        # the molecular-species level, so they must be paired by compound
        # identity (lm_id), not by the generic headgroup ("ST"/"FA") that would
        # collapse distinct sterols into a single self-loop -- or, for FA-class
        # oxylipins, be dropped entirely by the FA/acyl-CoA cofactor filter below.
        #
        # A specific fatty acid / acyl-CoA is the exception to "no generic form":
        # LMSD gives Arachidonic acid (LMFA01030001) the class-level generic
        # LMFA01010000, yet FA / acyl-CoA components are dropped from the class
        # path below as cofactors, so without this its oxylipin reactions
        # (Arachidonic acid -> PGG2, -> 12S-HETE) would reach neither path.
        measured_by_lm_id: Dict[str, str] = {}
        fatty_acyl_lm_ids: Set[str] = set()
        for lipid in getattr(dataset, "lipids", []) or []:
            lm_id = getattr(lipid, "lm_id", None)
            if not lm_id:
                continue
            if getattr(lipid, "generic_lm_id", None):
                if not self._is_fatty_acyl_lipid(lipid):
                    continue
                fatty_acyl_lm_ids.add(lm_id)
            display_name = self._get_lipid_display_name(lipid)
            if display_name:
                measured_by_lm_id.setdefault(lm_id, display_name)

        for reaction in getattr(dataset, "reactions", []) or []:
            # Named-compound pass: when a reaction connects exactly one measured
            # specific reactant to one measured specific product (joined by lm_id,
            # the only reliable key -- compound_name does not match the RefMet
            # standardized name), emit an identity-based edge keyed by the
            # measured display names and bypass the generic class logic.
            named_reactants = [c for c in reaction.reactants
                               if getattr(c, "compound_lm_id", None) in measured_by_lm_id]
            named_products = [c for c in reaction.products
                              if getattr(c, "compound_lm_id", None) in measured_by_lm_id]
            if (len(named_reactants) == 1 and len(named_products) == 1
                    and named_reactants[0].compound_lm_id != named_products[0].compound_lm_id
                    and not self._named_pass_would_hide_class_edge(
                        reaction, named_reactants[0], named_products[0], fatty_acyl_lm_ids)):
                r_lm = named_reactants[0].compound_lm_id
                p_lm = named_products[0].compound_lm_id
                register(
                    reaction,
                    measured_by_lm_id[r_lm],
                    measured_by_lm_id[p_lm],
                    CompoundRequirement.NONE,
                    False,
                    named_compound=True,
                    reactant_lm_id=r_lm,
                    product_lm_id=p_lm,
                )
                continue

            reactants = [component for component in reaction.reactants if self._component_headgroup(component) not in {None, "FA", "acyl CoA"}]
            products = [component for component in reaction.products if self._component_headgroup(component) not in {None, "FA", "acyl CoA"}]

            if len(reactants) == 1 and len(products) == 1:
                # Prefer the measured compound identity for a specific endpoint
                # that has no generic form (e.g. cholesterol esterification,
                # cholesterol <-> CE via acyl-CoA/FA): keying that side by "ST"
                # would strand it, since measured cholesterol is not a "ST"
                # species. The other (chain-bearing) side stays a normal class.
                reactant_class, reactant_lm_id = self._component_node(reactants[0], measured_by_lm_id)
                product_class, product_lm_id = self._component_node(products[0], measured_by_lm_id)
                if not reactant_class or not product_class:
                    continue
                compound_require, acyl_add = self._infer_compound_requirement(reaction)
                register(reaction, reactant_class, product_class, compound_require, acyl_add,
                         reactant_lm_id=reactant_lm_id, product_lm_id=product_lm_id)
                continue

            # Multi-substrate reactions such as sphingomyelin synthase
            # ('PC; Ceramide -> 1,2-DG; Sphingomyelin') are skipped by the 1:1
            # rule above, so the sphingolipid backbone edge the pathway view tracks
            # (Cer->SM, dhCer->dhSM) is otherwise lost. The sphingoid base and
            # N-acyl chain pass through unchanged, so derive that same-structure
            # backbone edge. Fire only with exactly one sphingolipid on each side
            # to avoid mis-pairing.
            sphingo_reactants = [hg for hg in (self._component_headgroup(c) for c in reactants) if hg in self.SPHINGO_BACKBONE_CLASSES]
            sphingo_products = [hg for hg in (self._component_headgroup(c) for c in products) if hg in self.SPHINGO_BACKBONE_CLASSES]
            if len(sphingo_reactants) == 1 and len(sphingo_products) == 1 and sphingo_reactants[0] != sphingo_products[0]:
                register(reaction, sphingo_reactants[0], sphingo_products[0], CompoundRequirement.NONE, False)

        return list(reaction_map.values()), reaction_lookup

    def _get_matching_inputs(
        self,
        dataset: LipidDataset,
    ) -> Tuple[List[str], List[str], List[str]]:
        lipid_names = [self._get_lipid_display_name(lipid) for lipid in dataset.lipids if self._get_lipid_display_name(lipid)]

        # Union all available sources rather than taking the first non-empty
        # one. Reaction extraction often returns only a sparse set of LM-ID'd
        # fatty acids (e.g. FA 16:0 + 2:0), which would otherwise short-circuit
        # the richer pool inferable from the dataset's own acyl chains and limit
        # FA-release / FACoA-addition matching to that sparse subset. Common
        # defaults are used only when nothing can be sourced from the dataset.
        # Detect measured FA / FaCoA from LMSD's sum-composition abbreviation
        # first ("FA 16:0", "CoA 18:1"), then the user's input name, then the
        # display name: RefMet standardises them to common names ("FaCoA(18:1)"
        # -> "Oleoyl-CoA", "FA(16:0)" -> "Palmitic acid") that neither match these
        # prefixes nor parse to an acyl chain, which silently made a dataset with
        # measured FA/FaCoA look like it had none (generated CoA pool, lyso
        # self-inference) and over-matched FA-release / FaCoA-addition pairs.
        def _measured(prefixes: Tuple[str, ...]) -> List[str]:
            found: List[str] = []
            for lipid in dataset.lipids:
                for name in (getattr(lipid, "abbrev", None), lipid.input_name, self._get_lipid_display_name(lipid)):
                    name = (name or "").strip()
                    if name.startswith(prefixes):
                        found.append(name)
                        break
            return found

        # Only unmodified FA count as measured: an oxylipin (PGD2, abbrev
        # "FA 20:4;O3") is neither released from a lipid nor turned into a CoA,
        # and counting it would switch off the generated pools below, leaving a
        # dataset whose only "FA" are oxylipins with no FA / CoA pool at all.
        measured_fa = [name for name in _measured(("FA(", "FA ")) if self._plain_fa_chain(name)]
        measured_facoa = _measured(("CoA ", "FACoA", "FaCoA"))

        # Mono-acyl (lyso) self-inference is gated on the dataset having no
        # measured FA/FaCoA species, mirroring legacy (parse_data.r):
        # it only synthesises an FA/FaCoA pool from lyso/CE/sphingo acyl chains
        # when the input carries no fatty acids of its own. When FAs *are*
        # measured, a lyso product (e.g. LPS in PS->LPS) must not seed the FA
        # pool that then validates its own release reaction, which would
        # over-match release pairs and inflate the subclass z-score.
        infer_mono_acyl = not (measured_fa or measured_facoa)
        # Neither measured: like legacy (parse_data.r), FA and FaCoA are generated from
        # the acyl chains of LPA, LPC, LPE, LPI, LPS, LPG, CE, Cer, dhCer, SM and
        # dhSM only, the same chains for both pools.
        generated_chains = generate_acyl_chains_from_lipids(lipid_names) if infer_mono_acyl else []

        if measured_fa and self.legacy_substrate_consumption:
            # Legacy mode: like legacy (fa_acyl from fa_processed_gr in
            # parse_data.r), only *processed* measured FA may be released, i.e.
            # those linked to another measured FA by an elongation/desaturation
            # step. FA with no step in the network (14:0, 22:6) are never released.
            fa_names = self._processed_fa_names(measured_fa)
        elif measured_fa:
            # FA species are measured: every measured (unmodified) FA may be
            # released. Release by a phospholipase/lipase does not depend on the
            # FA being elongated or desaturated, so the legacy processed-FA filter
            # is not applied. Oxidised FA (FA 20:4;O3, e.g. PGD2) are not the chain
            # released from the parent lipid and are left out. Nothing is added
            # from reactions or inferred chains.
            fa_names = self._ordered_union(
                [name for name in measured_fa if self._plain_fa_chain(name)]
            )
        elif infer_mono_acyl:
            # Neither FA nor FaCoA measured: FA generated from the listed classes
            # only. Nothing from reactions, other classes or a common-FA list.
            fa_names = [f"FA {chain}" for chain in generated_chains]
        else:
            # FaCoA measured but no FA.
            fa_names = self._ordered_union(
                extract_fa_from_reactions(dataset.reactions) if dataset.reactions else [],
                infer_fa_from_lipids(lipid_names, include_mono_acyl=infer_mono_acyl),
            ) or get_common_fa_names()

        if measured_facoa and self.facoa_from_measured_fa:
            # Measured CoA plus the CoA of every measured FA; still nothing from
            # reactions or inferred acyl chains.
            facoa_names = self._ordered_union(
                measured_facoa,
                self._facoa_from_measured_fa(measured_fa),
            )
        elif measured_facoa:
            # CoA species are explicitly present in the dataset: use exactly
            # those, and do not auto-generate additional CoA from reactions or
            # inferred acyl chains.
            facoa_names = self._ordered_union(measured_facoa)
        elif measured_fa:
            # FA measured, no CoA: like legacy (parse_data.r adds
            # FACoA(x) for every measured FA(x) and nothing else), the CoA pool
            # is exactly the CoA of each measured FA. Nothing comes from
            # reactions or inferred acyl chains, mirroring the FA pool above. Inferred
            # chains (e.g. the N-acyl 12:0 of Cer 18:1;O2/12:0) would otherwise
            # give a CoA with no matching FA, so DG -> TG would form without
            # its TG -> DG reverse.
            facoa_names = self._facoa_from_measured_fa(measured_fa)
        else:
            # Neither FA nor CoA measured: the CoA of each generated chain, the
            # same chains as the FA pool (legacy adds FA(x) and FaCoA(x) together).
            facoa_names = [f"CoA {chain}" for chain in generated_chains]

        return lipid_names, fa_names, facoa_names

    @staticmethod
    def _processed_fa_names(measured_fa: Sequence[str]) -> List[str]:
        """Measured FA taking part in at least one FA->FA reaction with another
        measured FA (legacy get_processed_groups over the FA reaction list)."""
        chain_of = lambda name: (re.search(r"(\d+:\d+)", name or "") or [None, None])[1]
        measured_chains = {chain_of(name) for name in measured_fa} - {None}
        processed = set()
        for reaction in get_fa_reactions():
            reactant = chain_of(str(reaction["reactant"]))
            product = chain_of(str(reaction["product"]))
            if reactant in measured_chains and product in measured_chains:
                processed.update((reactant, product))
        return [name for name in measured_fa if chain_of(name) in processed]

    @staticmethod
    def _plain_fa_chain(name: Optional[str]) -> Optional[str]:
        """Chain of an unmodified FA name (``FA 16:0`` / ``FA(16:0)`` -> ``16:0``);
        None for modified FA such as ``FA 20:4;O3`` (oxylipins)."""
        match = re.fullmatch(r"FA[ (](\d+:\d+)\)?", (name or "").strip())
        return match.group(1) if match else None

    @classmethod
    def _facoa_from_measured_fa(cls, measured_fa: Sequence[str]) -> List[str]:
        """One ``CoA x:y`` per measured FA, all of them (not only processed FA),
        as legacy does. Modified FA (``FA 20:4;O``) are skipped: legacy
        named them ``FACoA(20:4;O)``, which never matched a plain acyl chain."""
        chains = (cls._plain_fa_chain(name) for name in measured_fa)
        return [f"CoA {chain}" for chain in chains if chain]

    @staticmethod
    def _ordered_union(*groups: Sequence[str]) -> List[str]:
        """Concatenate name groups, preserving first-seen order and dropping dups."""
        seen = set()
        ordered: List[str] = []
        for group in groups:
            for name in group:
                if name and name not in seen:
                    seen.add(name)
                    ordered.append(name)
        return ordered

    def build_reaction_match_set(
        self,
        dataset: Optional[LipidDataset] = None,
    ) -> Tuple[PathwayReactionSet, Dict[str, List[ReactionData]]]:
        resolved_dataset = self._get_dataset(dataset)
        class_reactions, reaction_lookup = self._extract_class_reactions(resolved_dataset)
        lipid_names, fa_names, facoa_names = self._get_matching_inputs(resolved_dataset)
        result_set = match_pathway_reactions(
            lipid_names=lipid_names,
            reactions=class_reactions,
            fa_names=fa_names,
            facoa_names=facoa_names,
            use_full_structure=True,
        )
        result_set.dataset_lipid_count = len(resolved_dataset.lipids)
        # Greedy one-product-per-reactant claiming only in legacy mode. With it off
        # every reactant able to make a product keeps the pair, so forward and
        # backward species reactions both appear; FA-release subclass z-scores
        # then differ from legacy (e.g. PA->LPA 0.707 vs -1.520).
        if self.legacy_substrate_consumption:
            self._apply_legacy_substrate_consumption(
                result_set, order_key=self._dataset_order_key(resolved_dataset)
            )
        return result_set, reaction_lookup

    @staticmethod
    def _species_key(name: Optional[str]) -> str:
        return re.sub(r"[\s()]", "", name or "").upper()

    def _dataset_order_key(self, dataset: LipidDataset):
        """Sort key placing species in the order they appear in the input file.

        Legacy walks reactants in input-row order when it consumes
        products: r_match is the input file's first column filtered by class
        (parse_data.r / get_group_reaction_list), never sorted. When reactant and
        product levels differ, legacy collapses full names to sum composition and
        keeps the first occurrence, so each row also registers its sum-composition
        name. Species not found in the dataset sort last, by size.
        """
        position: Dict[str, int] = {}
        sum_position: Dict[str, int] = {}
        for index, lipid in enumerate(dataset.lipids):
            for name in (lipid.input_name, getattr(lipid, "standardized_name", None),
                         getattr(lipid, "shorthand_name", None)):
                key = self._species_key(name)
                if not key:
                    continue
                position.setdefault(key, index)
                try:
                    parsed = parse_lipid(name)
                except Exception:
                    continue
                sum_key = self._species_key(f"{parsed.headgroup} {parsed.sum_composition}")
                if sum_key:
                    sum_position.setdefault(sum_key, index)
        unknown = len(dataset.lipids) + 1

        def key(struct: Any) -> Tuple[int, int, int]:
            index = unknown
            for name in (getattr(struct, "input_name", None), getattr(struct, "full_name", None)):
                found = position.get(self._species_key(name))
                if found is not None:
                    index = found
                    break
            else:
                headgroup = getattr(struct, "headgroup", None)
                if headgroup:
                    found = sum_position.get(
                        self._species_key(f"{headgroup} {struct.sum_composition}")
                    )
                    if found is not None:
                        index = found
            return (index, struct.total_carbons, struct.total_double_bonds)

        return key

    def _apply_legacy_substrate_consumption(
        self,
        result_set: PathwayReactionSet,
        reaction_types: Optional[frozenset] = None,
        order_key: Optional[Any] = None,
    ) -> None:
        """Greedy one-pass substrate consumption matching legacy.

        Mirrors get_reaction_fa_coa (lib_parse_data.r): per class reaction, walk
        the reactants in order (input-row order via `_dataset_order_key` when
        called from build_reaction_match_set), let each claim
        the still-available product species, then remove those products from the
        pool so a later reactant cannot reuse them. Reactants that claim nothing
        are dropped. Applies only to sum-composition reactions; full-structure
        reactions are left as many-to-many (legacy get_reaction_fa_coa_full does
        not consume).

        Only FA-release and FACoA-addition reactions are consumed, because those
        are the only ones legacy routes through get_reaction_fa_coa. Cardiolipin
        (all-to-all), named-compound (is_molspecies), sphingoid-base
        (get_reaction_sphingo) and same-structure/desaturation reactions keep
        every pair, as in legacy.

        `reaction_types` limits consumption to those reaction types (default:
        FA-release and FaCoA-addition) and `order_key` sets the reactant order
        (default when omitted: ascending carbons, then double bonds; legacy
        parity needs the dataset row order from `_dataset_order_key`).
        """
        from .utils.chain_parser import StructureLevel

        consumed_types = reaction_types if reaction_types is not None else self.LEGACY_CONSUMED_REACTION_TYPES
        if order_key is None:
            order_key = lambda s: (s.total_carbons, s.total_double_bonds)

        for result in result_set.results.values():
            pairs = result.pairs
            if not pairs:
                continue
            if result.class_reaction.reaction_type not in consumed_types:
                continue
            # Legacy consumes only at sum-composition level.
            if any(
                getattr(pair.reactant, "level", None) == StructureLevel.FULL
                or getattr(pair.product, "level", None) == StructureLevel.FULL
                for pair in pairs
            ):
                continue

            by_reactant: Dict[str, List[Any]] = {}
            reactant_struct: Dict[str, Any] = {}
            for pair in pairs:
                key = pair.reactant.full_name
                by_reactant.setdefault(key, []).append(pair)
                reactant_struct.setdefault(key, pair.reactant)

            ordered = sorted(reactant_struct.values(), key=order_key)
            available = {pair.product.full_name for pair in pairs}
            kept: List[Any] = []
            for struct in ordered:
                claimed = [
                    pair
                    for pair in by_reactant[struct.full_name]
                    if pair.product.full_name in available
                ]
                if claimed:
                    kept.extend(claimed)
                    for pair in claimed:
                        available.discard(pair.product.full_name)
            result.pairs = kept
            result.pairs_matched = len(kept)

    def _match_set_cache_path(self, output_dir: Path) -> Path:
        # output_dir is the session's "biopan" dir; the match-set cache lives
        # alongside the dataset cache in the sibling "config" dir, so it is not
        # touched by _cleanup_generated_json_files (which only globs biopan/*.json).
        # The cached pairs differ between legacy and default pairing, so keep them
        # under separate file names to avoid cross-contamination within a session.
        # The FA-derived CoA pool likewise gets its own file.
        name = self.MATCH_SET_CACHE_NAME
        if self.legacy_substrate_consumption:
            name = name.replace(".json", "_legacy.json")
        if self.facoa_from_measured_fa:
            name = name.replace(".json", "_facoa_from_fa.json")
        return output_dir.parent / "config" / name

    def _load_or_build_match_set(
        self,
        output_dir: Path,
        dataset: LipidDataset,
    ) -> Tuple[PathwayReactionSet, Dict[str, List[ReactionData]]]:
        cache_path = self._match_set_cache_path(output_dir)
        if cache_path.exists():
            try:
                data = json.loads(cache_path.read_text(encoding="utf-8"))
                if data.get("pairing_version") != self.MATCH_SET_PAIRING_VERSION:
                    raise ValueError("reaction match set cache built by older pairing rules")
                result_set = PathwayReactionSet.model_validate(data["result_set"])
                reaction_lookup = {
                    key: [ReactionData.model_validate(item) for item in items]
                    for key, items in data["reaction_lookup"].items()
                }
                # Restore the UniProt gene lookup so per-graph/table builds do not
                # refetch gene symbols over the network (rhea_id -> [genes] is
                # comparison-independent and otherwise warmed during the build).
                cached_genes = data.get("uniprot_gene_lookup")
                if isinstance(cached_genes, dict):
                    self._uniprot_gene_lookup = {
                        str(rhea_id): list(genes or [])
                        for rhea_id, genes in cached_genes.items()
                    }
                cached_accessions = data.get("gene_uniprot_lookup")
                if isinstance(cached_accessions, dict):
                    self._gene_uniprot_lookup = {
                        str(symbol): str(accession)
                        for symbol, accession in cached_accessions.items()
                        if accession
                    }
                cached_taxonomy = data.get("gene_taxonomy_lookup")
                if isinstance(cached_taxonomy, dict):
                    self._gene_taxonomy_lookup = {
                        str(symbol): [str(tax) for tax in (taxa or [])]
                        for symbol, taxa in cached_taxonomy.items()
                    }
                cached_taxonomy_names = data.get("gene_taxonomy_name_lookup")
                if isinstance(cached_taxonomy_names, dict):
                    self._gene_taxonomy_name_lookup = {
                        str(symbol): [str(name) for name in (names or [])]
                        for symbol, names in cached_taxonomy_names.items()
                    }
                return result_set, reaction_lookup
            except Exception:
                logger.warning("Failed to load reaction match set cache from %s; rebuilding", cache_path, exc_info=True)

        result_set, reaction_lookup = self.build_reaction_match_set(dataset)

        try:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            payload = {
                "pairing_version": self.MATCH_SET_PAIRING_VERSION,
                "result_set": result_set.model_dump(mode="json"),
                "reaction_lookup": {
                    key: [item.model_dump(mode="json") for item in items]
                    for key, items in reaction_lookup.items()
                },
                # Persist the network-derived gene lookup warmed during the build.
                "uniprot_gene_lookup": dict(self._uniprot_gene_lookup),
                # Persist the gene -> UniProt accession map used for frontend links.
                "gene_uniprot_lookup": dict(self._gene_uniprot_lookup),
                # Persist the gene -> taxonomy ids map (human flag + hover).
                "gene_taxonomy_lookup": {k: list(v) for k, v in self._gene_taxonomy_lookup.items()},
                # Persist the gene -> taxonomy names map (hover tooltip).
                "gene_taxonomy_name_lookup": {k: list(v) for k, v in self._gene_taxonomy_name_lookup.items()},
            }
            cache_path.write_text(json.dumps(payload), encoding="utf-8")
        except Exception:
            logger.warning("Failed to write reaction match set cache to %s", cache_path, exc_info=True)

        return result_set, reaction_lookup

    def _group_samples(self, dataset: LipidDataset, group: str) -> List[str]:
        return [sample.sample_name for sample in dataset.samples if sample.group == group and sample.sample_name]

    @staticmethod
    def _round_zscore(z_score: float) -> float:
        if z_score == 0:
            return 0.0
        return float(f"{round(z_score, 3):.3f}")

    @staticmethod
    def _critical_zscore(p_value: float) -> float:
        return float(stats.norm.ppf(1 - p_value))

    @staticmethod
    def _mode_rank_value(score: float, mode: str) -> float:
        return score

    def _sum_lipid_values(
        self,
        lipid_names: Sequence[str],
        sample_names: Sequence[str],
        lipid_lookup: Dict[str, QuantifiedLipid],
    ) -> List[Optional[float]]:
        series: List[Optional[float]] = []
        for sample_name in sample_names:
            total = 0.0
            found = False
            for lipid_name in lipid_names:
                lipid = lipid_lookup.get(lipid_name)
                if lipid is None:
                    continue
                value = lipid.values.get(sample_name)
                if value is None:
                    continue
                if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
                    continue
                total += float(value)
                found = True
            series.append(total if found else None)
        return series

    @staticmethod
    def _is_missing(value: Optional[float]) -> bool:
        """True for None / NaN / Inf aggregates."""
        if value is None:
            return True
        return isinstance(value, float) and (math.isnan(value) or math.isinf(value))

    def _select_ratio_vectors(
        self,
        disease_products: Sequence[Optional[float]],
        disease_reactants: Sequence[Optional[float]],
        control_products: Sequence[Optional[float]],
        control_reactants: Sequence[Optional[float]],
        paired: bool,
    ) -> Optional[Tuple[List[float], List[float]]]:
        """Build the disease/control ratio vectors fed to the t-test.

        Mirrors the legacy R rules (lib_pathway_analysis.r,
        ``get_lipid_pathway_zscore`` / ``extract_zscore``):

        1. If *any* per-sample product or reactant sum is missing (None / NaN /
           Inf), the reaction is unscorable and ``None`` is returned (R's
           ``na_values == 0`` guard -> z-score 0).
        2. Samples whose reactant sum is 0 are dropped. For a balanced, unpaired
           design R removes the *union* of zero-reactant positions from both
           groups; this is reproduced when the two groups have equal length.
           For unequal groups (where R's cross-indexing is undefined) each group
           is filtered independently.
        3. If the number of dropped positions is >= n - 1 the reaction is
           unscorable (R's ``l < length(...) - 1`` guard).

        Returns ``(disease_ratios, control_ratios)`` or ``None`` to signal a
        zero z-score.
        """
        vectors = (disease_products, disease_reactants, control_products, control_reactants)
        if any(self._is_missing(value) for vector in vectors for value in vector):
            return None

        if not paired and len(disease_reactants) == len(control_reactants):
            size = len(disease_reactants)
            dropped = {
                index
                for index in range(size)
                if disease_reactants[index] == 0 or control_reactants[index] == 0
            }
            if dropped and len(dropped) >= size - 1:
                return None
            disease_ratios = [
                float(disease_products[i]) / float(disease_reactants[i])
                for i in range(size) if i not in dropped
            ]
            control_ratios = [
                float(control_products[i]) / float(control_reactants[i])
                for i in range(size) if i not in dropped
            ]
            return disease_ratios, control_ratios

        if paired:
            size = min(len(disease_reactants), len(control_reactants))
            indices = [
                index for index in range(size)
                if disease_reactants[index] != 0 and control_reactants[index] != 0
            ]
            disease_ratios = [float(disease_products[i]) / float(disease_reactants[i]) for i in indices]
            control_ratios = [float(control_products[i]) / float(control_reactants[i]) for i in indices]
            return disease_ratios, control_ratios

        disease_ratios = [
            float(product) / float(reactant)
            for product, reactant in zip(disease_products, disease_reactants) if reactant != 0
        ]
        control_ratios = [
            float(product) / float(reactant)
            for product, reactant in zip(control_products, control_reactants) if reactant != 0
        ]
        return disease_ratios, control_ratios

    def _compute_ratio_zscore(
        self,
        disease_products: Sequence[Optional[float]],
        disease_reactants: Sequence[Optional[float]],
        control_products: Sequence[Optional[float]],
        control_reactants: Sequence[Optional[float]],
        alt: str,
        paired: bool,
    ) -> float:
        selected = self._select_ratio_vectors(
            disease_products, disease_reactants, control_products, control_reactants, paired
        )
        if selected is None:
            return 0.0
        disease_values, control_values = selected

        if len(disease_values) <= 1 or len(control_values) <= 1:
            return 0.0

        # Welch's (unpaired) or paired t-test, computed directly with numpy and
        # scipy.special instead of stats.ttest_ind / stats.ttest_rel + stats.norm.
        # The scipy.stats wrappers build a frozen-distribution object (and format
        # its docstrings) on every call, which dominated the species-build cost
        # when run ~12k times per view; stdtr (Student-t CDF) and ndtri (inverse
        # normal CDF) are bare C ufuncs, giving identical results ~30x faster.
        disease = np.asarray(disease_values, dtype=float)
        control = np.asarray(control_values, dtype=float)

        t_stat: Optional[float] = None
        df: Optional[float] = None
        if paired:
            diff = disease - control
            n = diff.size
            var = diff.var(ddof=1)
            if n > 1 and np.isfinite(var) and var > 0.0:
                t_stat = float(diff.mean()) / math.sqrt(var / n)
                df = float(n - 1)
        else:
            n1 = disease.size
            n2 = control.size
            se1 = disease.var(ddof=1) / n1
            se2 = control.var(ddof=1) / n2
            denom = se1 + se2
            if np.isfinite(denom) and denom > 0.0:
                t_stat = float(disease.mean() - control.mean()) / math.sqrt(denom)
                # Welch–Satterthwaite degrees of freedom.
                df = (denom * denom) / (se1 * se1 / (n1 - 1) + se2 * se2 / (n2 - 1))

        if t_stat is None or df is None or not math.isfinite(t_stat) or not math.isfinite(df) or df <= 0.0:
            # Degenerate variance (e.g. all-equal values within a group): defer to
            # scipy.stats so the rare ±inf / NaN edge cases stay bit-for-bit
            # identical to the original implementation. Negligible cost since this
            # path almost never fires on real continuous data.
            return self._compute_ratio_zscore_scipy(disease_values, control_values, alt, paired)

        # One-sided p-value matching scipy's `alternative` semantics
        # (stdtr(df, x) is the Student-t CDF P(T <= x)).
        if alt == "greater":
            p_value = 1.0 - float(stdtr(df, t_stat))
        elif alt == "less":
            p_value = float(stdtr(df, t_stat))
        else:  # two-sided
            p_value = 2.0 * (1.0 - float(stdtr(df, abs(t_stat))))

        if not math.isfinite(p_value):
            return 0.0

        z_score = float(ndtri(1.0 - p_value))
        if math.isnan(z_score):
            return 0.0
        return self._round_zscore(z_score)

    def _compute_ratio_zscore_scipy(
        self,
        disease_values: Sequence[float],
        control_values: Sequence[float],
        alt: str,
        paired: bool,
    ) -> float:
        """Original scipy.stats ratio z-score, used only for the degenerate
        zero/non-finite-variance cases the fast path defers, so their exact
        ±inf / NaN handling is preserved."""
        try:
            if paired:
                test_result = stats.ttest_rel(disease_values, control_values, alternative=alt)
            else:
                test_result = stats.ttest_ind(disease_values, control_values, equal_var=False, alternative=alt)
        except Exception:
            return 0.0

        p_value = getattr(test_result, "pvalue", None)
        if p_value is None or math.isnan(p_value) or math.isinf(p_value):
            return 0.0

        z_score = float(stats.norm.ppf(1 - p_value))
        if math.isnan(z_score):
            return 0.0
        return self._round_zscore(z_score)

    def _score_pair(
        self,
        pair: SpeciesReactionPair,
        lipid_lookup: Dict[str, QuantifiedLipid],
        disease_samples: Sequence[str],
        control_samples: Sequence[str],
        alt: str,
        paired: bool,
    ) -> float:
        reactant_name = self._display_name_for_structure(pair.reactant, lipid_lookup)
        product_name = self._display_name_for_structure(pair.product, lipid_lookup)
        disease_products = self._sum_lipid_values([product_name], disease_samples, lipid_lookup)
        disease_reactants = self._sum_lipid_values([reactant_name], disease_samples, lipid_lookup)
        control_products = self._sum_lipid_values([product_name], control_samples, lipid_lookup)
        control_reactants = self._sum_lipid_values([reactant_name], control_samples, lipid_lookup)
        return self._compute_ratio_zscore(
            disease_products,
            disease_reactants,
            control_products,
            control_reactants,
            alt=alt,
            paired=paired,
        )

    def _score_result(
        self,
        result: ReactionMatchResult,
        lipid_lookup: Dict[str, QuantifiedLipid],
        disease_samples: Sequence[str],
        control_samples: Sequence[str],
        alt: str,
        paired: bool,
    ) -> float:
        if not result.pairs:
            return 0.0
        reactant_names = sorted({self._display_name_for_structure(pair.reactant, lipid_lookup) for pair in result.pairs})
        product_names = sorted({self._display_name_for_structure(pair.product, lipid_lookup) for pair in result.pairs})
        disease_products = self._sum_lipid_values(product_names, disease_samples, lipid_lookup)
        disease_reactants = self._sum_lipid_values(reactant_names, disease_samples, lipid_lookup)
        control_products = self._sum_lipid_values(product_names, control_samples, lipid_lookup)
        control_reactants = self._sum_lipid_values(reactant_names, control_samples, lipid_lookup)
        return self._compute_ratio_zscore(
            disease_products,
            disease_reactants,
            control_products,
            control_reactants,
            alt=alt,
            paired=paired,
        )

    def _diagnose_ratio(
        self,
        reactant_names: Sequence[str],
        product_names: Sequence[str],
        lipid_lookup: Dict[str, QuantifiedLipid],
        disease_samples: Sequence[str],
        control_samples: Sequence[str],
        alt: str,
        paired: bool,
    ) -> Dict[str, Any]:
        """Expose every intermediate behind a single ratio z-score.

        Mirrors `_compute_ratio_zscore` step for step so the per-sample product
        and reactant sums, the per-sample ratios, the cleaned vectors actually
        fed to the t-test, and the resulting t-statistic / p-value / z-score can
        all be diffed against the legacy R output for the same reaction.
        """
        reactant_names = sorted(set(reactant_names))
        product_names = sorted(set(product_names))

        disease_products = self._sum_lipid_values(product_names, disease_samples, lipid_lookup)
        disease_reactants = self._sum_lipid_values(reactant_names, disease_samples, lipid_lookup)
        control_products = self._sum_lipid_values(product_names, control_samples, lipid_lookup)
        control_reactants = self._sum_lipid_values(reactant_names, control_samples, lipid_lookup)

        def _ratios(products: Sequence[Optional[float]], reactants: Sequence[Optional[float]]) -> List[Optional[float]]:
            ratios: List[Optional[float]] = []
            for product, reactant in zip(products, reactants):
                if product is None or reactant is None or reactant == 0:
                    ratios.append(None)
                else:
                    ratios.append(float(product) / float(reactant))
            return ratios

        disease_ratios = _ratios(disease_products, disease_reactants)
        control_ratios = _ratios(control_products, control_reactants)

        # Use the exact selection routine that scoring uses, so the reported
        # t-test inputs match the z-score below. None signals an unscorable
        # reaction (missing aggregate or too many zero-reactant samples).
        selected = self._select_ratio_vectors(
            disease_products, disease_reactants, control_products, control_reactants, paired
        )
        disease_used, control_used = selected if selected is not None else ([], [])

        diagnostic: Dict[str, Any] = {
            "reactant_species": reactant_names,
            "product_species": product_names,
            "per_sample": {
                "disease": [
                    {"sample": sample, "product_sum": product, "reactant_sum": reactant, "ratio": ratio}
                    for sample, product, reactant, ratio in zip(disease_samples, disease_products, disease_reactants, disease_ratios)
                ],
                "control": [
                    {"sample": sample, "product_sum": product, "reactant_sum": reactant, "ratio": ratio}
                    for sample, product, reactant, ratio in zip(control_samples, control_products, control_reactants, control_ratios)
                ],
            },
            "disease_ratios_used": disease_used,
            "control_ratios_used": control_used,
            "n_disease_used": len(disease_used),
            "n_control_used": len(control_used),
            "t_statistic": None,
            "p_value": None,
        }

        if len(disease_used) > 1 and len(control_used) > 1:
            try:
                if paired:
                    test_result = stats.ttest_rel(disease_used, control_used, alternative=alt)
                else:
                    test_result = stats.ttest_ind(disease_used, control_used, equal_var=False, alternative=alt)
                diagnostic["t_statistic"] = float(getattr(test_result, "statistic", float("nan")))
                diagnostic["p_value"] = float(getattr(test_result, "pvalue", float("nan")))
            except Exception as exc:  # pragma: no cover - defensive
                diagnostic["t_error"] = str(exc)

        diagnostic["z_score"] = self._compute_ratio_zscore(
            disease_products,
            disease_reactants,
            control_products,
            control_reactants,
            alt=alt,
            paired=paired,
        )
        return diagnostic

    def diagnose_reaction(
        self,
        reaction_key: str,
        disease_group: str,
        control_group: str,
        *,
        level: str = "class",
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
    ) -> Dict[str, Any]:
        """Dump the inputs and intermediate values behind one reaction z-score.

        Use this to diff dev against the legacy R tool for a single
        reaction (e.g. ``diagnose_reaction("PS,LPS", disease, control)``).

        At ``level='class'`` the diagnostic mirrors `_score_result` (sums every
        matched reactant/product species). At ``level='species'`` it returns one
        block per matched pair, mirroring `_score_pair`.
        """
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None:
            result_set, _ = self.build_reaction_match_set(resolved_dataset)

        key = reaction_key.lower()
        result = result_set.results.get(key)
        if result is None:
            return {
                "reaction_key": reaction_key,
                "error": "reaction not found in match set",
                "available_keys": sorted(result_set.results),
            }

        lipid_lookup = self._build_lipid_lookup(resolved_dataset)
        disease_samples = self._group_samples(resolved_dataset, disease_group)
        control_samples = self._group_samples(resolved_dataset, control_group)
        alt = "greater" if mode in {"active", "most_active"} else "less"

        summary: Dict[str, Any] = {
            "reaction_key": reaction_key,
            "level": level,
            "mode": mode,
            "alt": alt,
            "paired": paired,
            "disease_group": disease_group,
            "control_group": control_group,
            "disease_samples": list(disease_samples),
            "control_samples": list(control_samples),
            "pairs_matched": len(result.pairs),
            "fa_pool": sorted(result_set.fa_species),
            "facoa_pool": sorted(result_set.facoa_species),
        }

        if level == "species":
            pair_diags: List[Dict[str, Any]] = []
            for pair in result.pairs:
                reactant_name = self._display_name_for_structure(pair.reactant, lipid_lookup)
                product_name = self._display_name_for_structure(pair.product, lipid_lookup)
                diag = self._diagnose_ratio(
                    [reactant_name], [product_name], lipid_lookup,
                    disease_samples, control_samples, alt, paired,
                )
                pair_diags.append(diag)
            summary["pairs"] = pair_diags
            return summary

        reactant_names = sorted({self._display_name_for_structure(pair.reactant, lipid_lookup) for pair in result.pairs})
        product_names = sorted({self._display_name_for_structure(pair.product, lipid_lookup) for pair in result.pairs})
        summary.update(
            self._diagnose_ratio(
                reactant_names, product_names, lipid_lookup,
                disease_samples, control_samples, alt, paired,
            )
        )
        return summary

    def _gene_text(self, result: ReactionMatchResult, reaction_lookup: Dict[str, List[ReactionData]]) -> str:
        genes = list(result.class_reaction.genes)
        for reaction in reaction_lookup.get(result.reaction_key, []):
            genes.extend(self._get_reaction_gene_symbols(reaction))
        ordered: List[str] = []
        seen = set()
        for gene in genes:
            if gene and gene not in seen:
                ordered.append(gene)
                seen.add(gene)
        return ",".join(ordered) if ordered else "NA"

    @staticmethod
    def _unique_pathway_type(value: Any) -> List[str]:
        if value is None:
            return []
        if isinstance(value, (list, tuple, set)):
            values = value
        else:
            values = [value]
        ordered: List[str] = []
        seen = set()
        for item in values:
            text = str(item).strip()
            if text and text not in seen:
                ordered.append(text)
                seen.add(text)
        return ordered

    def _get_result_pathways(
        self,
        result: ReactionMatchResult,
        reaction_lookup: Dict[str, List[ReactionData]],
    ) -> List[Dict[str, Any]]:
        ordered: List[Dict[str, Any]] = []
        seen = set()
        for reaction in reaction_lookup.get(result.reaction_key, []):
            for entry in getattr(reaction, "pathways", []) or []:
                if not isinstance(entry, dict):
                    continue
                pathway_name = str(entry.get("pathway_name") or entry.get("name") or "").strip()
                pathway_types = self._unique_pathway_type(entry.get("pathway_type") or entry.get("type") or entry.get("classification"))
                if not pathway_name and not pathway_types:
                    continue
                key = (pathway_name, tuple(pathway_types))
                if key in seen:
                    continue
                seen.add(key)
                ordered.append({
                    "pathway_name": pathway_name,
                    "pathway_type": pathway_types,
                })
        return ordered

    @staticmethod
    def _format_pathway_labels(pathways: Sequence[Dict[str, Any]]) -> str:
        labels: List[str] = []
        seen = set()
        for entry in pathways:
            # Show only the readable pathway name. The `pathway_type` from the reactions
            # API is a Pathway-Ontology list (e.g. ["Pathway", "http://identifiers.org/pw/..."])
            # and is not meant for display; fall back to its non-URL terms only when the
            # entry has no name.
            pathway_name = str(entry.get("pathway_name") or "").strip()
            if pathway_name:
                label = pathway_name
            else:
                categories = [
                    str(item).strip() for item in entry.get("pathway_type", [])
                    if str(item).strip() and "://" not in str(item)
                ]
                label = "/".join(categories)
            if label and label not in seen:
                labels.append(label)
                seen.add(label)
        return ", ".join(labels) if labels else "NA"

    def _get_pathway_keys(self, pathways: Sequence[Dict[str, Any]]) -> List[str]:
        keys: List[str] = []
        seen = set()
        for entry in pathways:
            pathway_name = str(entry.get("pathway_name") or "").strip()
            categories = [str(item).strip() for item in entry.get("pathway_type", []) if str(item).strip()]
            label = pathway_name or " / ".join(categories)
            if label and label not in seen:
                keys.append(label)
                seen.add(label)
        return keys

    @staticmethod
    def _merge_genes(gene_lists: Sequence[Sequence[str]]) -> str:
        ordered: List[str] = []
        seen = set()
        for gene_list in gene_lists:
            for gene in gene_list:
                gene_text = str(gene).strip()
                if gene_text and gene_text != "NA" and gene_text not in seen:
                    ordered.append(gene_text)
                    seen.add(gene_text)
        return ",".join(ordered) if ordered else "NA"

    def _edge_gene_list(self, result: ReactionMatchResult, reaction_lookup: Dict[str, List[ReactionData]]) -> List[str]:
        gene_text = self._gene_text(result, reaction_lookup)
        if not gene_text or gene_text == "NA":
            return []
        return [entry.strip() for entry in gene_text.split(",") if entry.strip()]

    def _build_reaction_edges(
        self,
        disease_group: str,
        control_group: str,
        level: str,
        dataset: LipidDataset,
        result_set: PathwayReactionSet,
        reaction_lookup: Dict[str, List[ReactionData]],
        paired: bool,
        mode: str,
    ) -> List[Dict[str, Any]]:
        lipid_lookup = self._build_lipid_lookup(dataset)
        disease_samples = self._group_samples(dataset, disease_group)
        control_samples = self._group_samples(dataset, control_group)
        alt = "greater" if mode in {"active", "most_active"} else "less"
        edges: List[Dict[str, Any]] = []

        for result in result_set.results.values():
            if not result.has_pairs:
                continue
            edge_genes = self._edge_gene_list(result, reaction_lookup)
            edge_pathways = self._get_result_pathways(result, reaction_lookup)
            pathway_keys = self._get_pathway_keys(edge_pathways)
            pathway_label = self._format_pathway_labels(edge_pathways)

            if level == "class":
                reactant = result.class_reaction.reactant_class
                product = result.class_reaction.product_class
                score = self._score_result(result, lipid_lookup, disease_samples, control_samples, alt=alt, paired=paired)
                edges.append({
                    "source_label": reactant,
                    "target_label": product,
                    "source_id": self._safe_node_id(reactant),
                    "target_id": self._safe_node_id(product),
                    "source_lm_id": result.class_reaction.reactant_lm_id or (lipidmaps_headgroups.get(reactant, [""])[0] if reactant in lipidmaps_headgroups else ""),
                    "target_lm_id": result.class_reaction.product_lm_id or (lipidmaps_headgroups.get(product, [""])[0] if product in lipidmaps_headgroups else ""),
                    "edge_id": self._safe_edge_id(reactant, product),
                    "score": score,
                    "genes": edge_genes,
                    "pathways": edge_pathways,
                    "pathway_keys": pathway_keys,
                    "pathway_label": pathway_label,
                })
                continue

            for pair in result.pairs:
                reactant_label = self._display_name_for_structure(pair.reactant, lipid_lookup)
                product_label = self._display_name_for_structure(pair.product, lipid_lookup)
                score = self._score_pair(pair, lipid_lookup, disease_samples, control_samples, alt=alt, paired=paired)
                edges.append({
                    "source_label": reactant_label,
                    "target_label": product_label,
                    "source_id": self._safe_node_id(reactant_label),
                    "target_id": self._safe_node_id(product_label),
                    "source_lm_id": "",
                    "target_lm_id": "",
                    "edge_id": self._safe_edge_id(reactant_label, product_label),
                    "score": score,
                    "genes": edge_genes,
                    "pathways": edge_pathways,
                    "pathway_keys": pathway_keys,
                    "pathway_label": pathway_label,
                })
        return edges

    def _get_reaction_edges_cached(
        self,
        disease_group: str,
        control_group: str,
        level: str,
        dataset: LipidDataset,
        result_set: PathwayReactionSet,
        reaction_lookup: Dict[str, List[ReactionData]],
        paired: bool,
        mode: str,
    ) -> List[Dict[str, Any]]:
        cache_key = (
            id(dataset),
            disease_group,
            control_group,
            level,
            paired,
            mode,
        )
        cached = self._edge_cache.get(cache_key)
        if cached is None:
            cached = self._build_reaction_edges(
                disease_group=disease_group,
                control_group=control_group,
                level=level,
                dataset=dataset,
                result_set=result_set,
                reaction_lookup=reaction_lookup,
                paired=paired,
                mode=mode,
            )
            self._edge_cache[cache_key] = cached
        return cached

    def _select_significant_edges(
        self,
        edges: Sequence[Dict[str, Any]],
        p_value: float,
        mode: str,
    ) -> List[Dict[str, Any]]:
        cutoff = self._critical_zscore(p_value)
        return [
            edge
            for edge in edges
            if self._mode_rank_value(edge["score"], mode) > cutoff
        ]

    def _chain_score(self, scores: Sequence[float]) -> float:
        if not scores:
            return 0.0
        return self._round_zscore(sum(scores) / math.sqrt(len(scores)))

    def _pathway_chain_rows(
        self,
        edges: Sequence[Dict[str, Any]],
        subset: str,
        p_value: float,
        mode: str,
        max_depth: int = 6,
        max_rows: int = 2000,
        beam_width: int = 24,
    ) -> List[Dict[str, Any]]:
        cutoff = self._critical_zscore(p_value)
        adjacency: Dict[str, List[Dict[str, Any]]] = {}
        label_lookup: Dict[str, str] = {}
        state_scores: Dict[Tuple[str, Tuple[str, ...]], List[float]] = {}
        for edge in edges:
            adjacency.setdefault(edge["source_id"], []).append(edge)
            label_lookup[edge["source_id"]] = edge["source_label"]
            label_lookup[edge["target_id"]] = edge["target_label"]

        for edge_list in adjacency.values():
            edge_list.sort(key=lambda edge: self._mode_rank_value(edge["score"], mode), reverse=True)

        chains: Dict[str, Dict[str, Any]] = {}

        def walk(
            node_id: str,
            node_labels: List[str],
            chain_edges: List[Dict[str, Any]],
            shared_keys: Optional[set[str]],
            visited: set[str],
        ) -> None:
            if len(chains) >= max_rows:
                return
            for edge in adjacency.get(node_id, []):
                target_id = edge["target_id"]
                if target_id in visited:
                    continue

                edge_keys = set(edge["pathway_keys"])
                next_shared = set(edge_keys) if shared_keys is None else set(shared_keys) & edge_keys
                if subset == "pathway" and not next_shared:
                    continue

                next_edges = chain_edges + [edge]
                next_labels = node_labels + [edge["target_label"]]
                score = self._chain_score([item["score"] for item in next_edges])
                if self._mode_rank_value(score, mode) <= cutoff:
                    continue

                state_key = (target_id, tuple(sorted(next_shared)))
                prior_scores = state_scores.setdefault(state_key, [])
                ranked_score = self._mode_rank_value(score, mode)
                if len(prior_scores) >= beam_width and ranked_score <= min(prior_scores):
                    continue
                prior_scores.append(ranked_score)
                prior_scores.sort(reverse=True)
                if len(prior_scores) > beam_width:
                    del prior_scores[beam_width:]

                chain_key = "&#8594;".join(next_labels)
                prefix_key = "&#8594;".join(node_labels)
                if prefix_key in chains:
                    del chains[prefix_key]

                shared_pathways = [pathway for pathway in edge["pathways"] if (pathway.get("pathway_name") or " / ".join(pathway.get("pathway_type", []))) in next_shared]
                pathway_label = self._format_pathway_labels(shared_pathways)
                genes = self._merge_genes([item["genes"] for item in next_edges])
                chains[chain_key] = {
                    "data": {
                        "pathway": chain_key,
                        "score": score,
                        "gene": genes,
                        "class": pathway_label,
                    },
                    "edge_ids": [item["edge_id"] for item in next_edges],
                    "node_ids": [item["source_id"] for item in next_edges] + [next_edges[-1]["target_id"]],
                    "edge_scores": [item["score"] for item in next_edges],
                }

                if len(next_edges) >= max_depth or len(chains) >= max_rows:
                    continue

                walk(
                    target_id,
                    next_labels,
                    next_edges,
                    next_shared,
                    visited | {target_id},
                )

        for start_id in sorted(adjacency):
            walk(start_id, [label_lookup[start_id]], [], None, {start_id})

        rows = list(chains.values())
        rows.sort(key=lambda row: self._mode_rank_value(row["data"]["score"], mode), reverse=True)
        return rows

    def _most_significant_rows(self, rows: Sequence[Dict[str, Any]], mode: str) -> List[Dict[str, Any]]:
        selected: Dict[str, Dict[str, Any]] = {}
        for row in rows:
            node_ids = row.get("node_ids", [])
            if len(node_ids) < 2:
                continue
            root = node_ids[0]
            current = selected.get(root)
            if current is None:
                selected[root] = row
                continue

            current_nodes = current.get("node_ids", [])
            current_scores = current.get("edge_scores", [])
            new_scores = row.get("edge_scores", [])
            replace = False
            same_length = min(len(current_nodes), len(node_ids))
            for index in range(1, same_length):
                if node_ids[index] != current_nodes[index]:
                    new_score = new_scores[index - 1] if index - 1 < len(new_scores) else float("-inf")
                    current_score = current_scores[index - 1] if index - 1 < len(current_scores) else float("-inf")
                    replace = self._mode_rank_value(new_score, mode) > self._mode_rank_value(current_score, mode)
                    break
            if not replace and self._mode_rank_value(row["data"]["score"], mode) > self._mode_rank_value(current["data"]["score"], mode):
                replace = True
            if replace:
                selected[root] = row

        result = list(selected.values())
        result.sort(key=lambda row: self._mode_rank_value(row["data"]["score"], mode), reverse=True)
        return result

    def _rows_to_highlight(self, rows: Sequence[Dict[str, Any]]) -> Dict[str, str]:
        node_ids: List[str] = []
        edge_ids: List[str] = []
        for row in rows:
            node_ids.extend(row.get("node_ids", []))
            edge_ids.extend(row.get("edge_ids", []))
        unique_nodes = sorted(set(node_ids))
        unique_edges = sorted(set(edge_ids))
        return {
            "nodes": ",".join(f"#{node_id}" for node_id in unique_nodes),
            "edges": ",".join(f"#{edge_id}" for edge_id in unique_edges),
        }

    def _iter_pathway_results(
        self,
        result_set: PathwayReactionSet,
        reaction_lookup: Dict[str, List[ReactionData]],
    ) -> Iterable[Tuple[ReactionMatchResult, List[Dict[str, Any]]]]:
        for result in result_set.results.values():
            if not result.has_pairs:
                continue
            pathways = self._get_result_pathways(result, reaction_lookup)
            if pathways:
                yield result, pathways

    def build_reaction_tree(
        self,
        level: str = "class",
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
    ) -> List[Dict[str, Any]]:
        resolved_dataset = self._get_dataset(dataset)
        resolved_result_set = result_set or self.build_reaction_match_set(resolved_dataset)[0]

        # Top level of the filter tree is the LIPID MAPS category, as it was when
        # the legacy tool read biopan_reaction.class; see lipidmaps.data.utils.lipid_categories.
        by_category: "OrderedDict[str, Dict[str, Any]]" = OrderedDict()

        def bucket(class_name: str) -> Dict[str, Any]:
            return by_category.setdefault(category_for(class_name), {})

        if level == "class":
            for result in resolved_result_set.results.values():
                if not result.has_pairs:
                    continue
                for class_name in (result.class_reaction.reactant_class, result.class_reaction.product_class):
                    bucket(class_name).setdefault(class_name, None)

            return [
                {
                    "text": category,
                    "children": [{"text": name} for name in sorted(classes)],
                }
                for category, classes in sorted(by_category.items(), key=lambda kv: category_sort_key(kv[0]))
            ]

        lipid_lookup = self._build_lipid_lookup(resolved_dataset)
        for result in resolved_result_set.results.values():
            if not result.has_pairs:
                continue
            for pair in result.pairs:
                for structure in (pair.reactant, pair.product):
                    classes = bucket(structure.headgroup)
                    species = classes.setdefault(structure.headgroup, set())
                    species.add(self._display_name_for_structure(structure, lipid_lookup))

        return [
            {
                "text": category,
                "children": [
                    {
                        "text": class_name,
                        "children": [{"text": species} for species in sorted(classes[class_name])],
                    }
                    for class_name in sorted(classes)
                ],
            }
            for category, classes in sorted(by_category.items(), key=lambda kv: category_sort_key(kv[0]))
        ]

    def build_pathway_tree(
        self,
        level: str = "class",
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
    ) -> List[Dict[str, Any]]:
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None or reaction_lookup is None:
            result_set, reaction_lookup = self.build_reaction_match_set(resolved_dataset)

        lipid_lookup = self._build_lipid_lookup(resolved_dataset)
        grouped: "OrderedDict[str, OrderedDict[str, set[str]]]" = OrderedDict()
        for result, pathways in self._iter_pathway_results(result_set, reaction_lookup):
            # Group/label by the readable pathway name (same key the graph edges use via
            # _get_pathway_keys), not the raw Pathway-Ontology `pathway_type` array.
            ordered_categories = self._get_pathway_keys(pathways)
            for category in ordered_categories:
                category_bucket = grouped.setdefault(category, OrderedDict())
                if level == "class":
                    for class_name in (result.class_reaction.reactant_class, result.class_reaction.product_class):
                        category_bucket.setdefault(class_name, set())
                else:
                    for pair in result.pairs:
                        category_bucket.setdefault(pair.reactant.headgroup, set()).add(self._display_name_for_structure(pair.reactant, lipid_lookup))
                        category_bucket.setdefault(pair.product.headgroup, set()).add(self._display_name_for_structure(pair.product, lipid_lookup))

        tree: List[Dict[str, Any]] = []
        for category, classes in grouped.items():
            children: List[Dict[str, Any]] = []
            for class_name in sorted(classes):
                species = classes[class_name]
                if level == "class":
                    children.append({"text": class_name})
                else:
                    children.append({
                        "text": class_name,
                        "children": [{"text": name} for name in sorted(species)],
                    })
            tree.append({"text": category, "children": children})
        return tree

    def build_reaction_graph(
        self,
        disease_group: str,
        control_group: str,
        level: str = "class",
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
    ) -> Dict[str, Any]:
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None or reaction_lookup is None:
            result_set, reaction_lookup = self.build_reaction_match_set(resolved_dataset)
        edge_rows = self._get_reaction_edges_cached(
            disease_group=disease_group,
            control_group=control_group,
            level=level,
            dataset=resolved_dataset,
            result_set=result_set,
            reaction_lookup=reaction_lookup,
            paired=paired,
            mode=mode,
        )

        node_map: Dict[str, Dict[str, Any]] = {}
        edges: List[Dict[str, Any]] = []
        for row in edge_rows:
            source_name = row["source_label"] if level == "class" else ""
            target_name = row["target_label"] if level == "class" else ""
            node_map.setdefault(row["source_id"], {"data": {"id": row["source_id"], "lm_id": row["source_lm_id"], "label": row["source_label"], "name": source_name, "shape": self._node_shape(row["source_label"], row["source_lm_id"])}})
            node_map.setdefault(row["target_id"], {"data": {"id": row["target_id"], "lm_id": row["target_lm_id"], "label": row["target_label"], "name": target_name, "shape": self._node_shape(row["target_label"], row["target_lm_id"])}})
            edges.append({
                "data": {
                    "id": row["edge_id"],
                    "source": row["source_id"],
                    "target": row["target_id"],
                    "weight": row["score"],
                    "color": "#24a19c" if row["score"] > 0 else "#A634C7",
                }
            })
        return {"nodes": list(node_map.values()), "edges": edges}

    def build_pathway_graph(
        self,
        disease_group: str,
        control_group: str,
        level: str = "class",
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
    ) -> Dict[str, Any]:
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None or reaction_lookup is None:
            result_set, reaction_lookup = self.build_reaction_match_set(resolved_dataset)
        edge_rows = [
            edge for edge in self._get_reaction_edges_cached(
                disease_group=disease_group,
                control_group=control_group,
                level=level,
                dataset=resolved_dataset,
                result_set=result_set,
                reaction_lookup=reaction_lookup,
                paired=paired,
                mode=mode,
            )
            if edge["pathway_keys"]
        ]

        node_map: Dict[str, Dict[str, Any]] = {}
        edges: List[Dict[str, Any]] = []
        for row in edge_rows:
            source_name = row["source_label"] if level == "class" else {}
            target_name = row["target_label"] if level == "class" else {}
            node_map.setdefault(row["source_id"], {"data": {"id": row["source_id"], "lm_id": row["source_lm_id"], "label": row["source_label"], "name": source_name, "shape": self._node_shape(row["source_label"], row["source_lm_id"])}})
            node_map.setdefault(row["target_id"], {"data": {"id": row["target_id"], "lm_id": row["target_lm_id"], "label": row["target_label"], "name": target_name, "shape": self._node_shape(row["target_label"], row["target_lm_id"])}})
            edges.append({
                "data": {
                    "id": row["edge_id"],
                    "source": row["source_id"],
                    "target": row["target_id"],
                    "weight": row["score"],
                    "color": "#24a19c" if row["score"] > 0 else "#A634C7",
                }
            })
        return {"nodes": list(node_map.values()), "edges": edges}

    # ------------------------------------------------------------------ #
    # Fatty-acid pathway view (ported from legacy type='fa')        #
    #                                                                      #
    # The FA view is an independent FA->FA conversion network (elongation /#
    # desaturation, see fa_reactions.py). It reuses the same per-sample     #
    # ratio z-score as the lipid views (_sum_lipid_values +                #
    # _compute_ratio_zscore), so it does not affect lipid scoring at all.   #
    # ------------------------------------------------------------------ #
    FA_GRAPH_MODES: ClassVar[Tuple[str, ...]] = ("active", "suppressed")
    FA_HIGHLIGHT_MODES: ClassVar[Tuple[str, ...]] = ("active", "suppressed")
    FA_TABLE_MODES: ClassVar[Tuple[str, ...]] = ("active", "suppressed", "most_active", "most_suppressed")

    @staticmethod
    def _fa_alt(mode: str) -> str:
        return "greater" if mode in {"active", "most_active"} else "less"

    @staticmethod
    def _canonical_fa(name: str) -> str:
        """Canonical FA key: lowercased, parentheses/spaces stripped.

        Makes the curated network entries (``FA(16:0)``) match whatever the
        dataset uses (``FA(16:0)`` / ``FA 16:0`` / ``fa(16:0)``).
        """
        return re.sub(r"[\s()]", "", str(name).strip().lower())

    @staticmethod
    def _fa_display_name(name: str) -> str:
        """Shorthand FA display name: ``FA(16:0)`` -> ``FA 16:0``."""
        match = re.match(r"^FA\((.+)\)$", str(name).strip(), re.IGNORECASE)
        if match:
            return f"FA {match.group(1)}"
        return str(name).strip()

    def _measured_fa_index(self, lipid_lookup: Dict[str, QuantifiedLipid]) -> Dict[str, str]:
        """Map canonical FA species name -> actual lipid_lookup key."""
        index: Dict[str, str] = {}
        for key in lipid_lookup:
            lowered = key.strip().lower()
            if lowered.startswith("fa(") or lowered.startswith("fa "):
                index.setdefault(self._canonical_fa(key), key)
        return index

    def _fa_scored_edges(
        self,
        disease_group: str,
        control_group: str,
        mode: str,
        paired: bool,
        dataset: LipidDataset,
    ) -> List[Dict[str, Any]]:
        lipid_lookup = self._build_lipid_lookup(dataset)
        disease_samples = self._group_samples(dataset, disease_group)
        control_samples = self._group_samples(dataset, control_group)
        alt = self._fa_alt(mode)
        fa_index = self._measured_fa_index(lipid_lookup)

        edges: List[Dict[str, Any]] = []
        for reaction in get_fa_reactions():
            reactant = str(reaction["reactant"])
            product = str(reaction["product"])
            reactant_key = fa_index.get(self._canonical_fa(reactant))
            product_key = fa_index.get(self._canonical_fa(product))
            if not reactant_key or not product_key:
                continue
            disease_products = self._sum_lipid_values([product_key], disease_samples, lipid_lookup)
            disease_reactants = self._sum_lipid_values([reactant_key], disease_samples, lipid_lookup)
            control_products = self._sum_lipid_values([product_key], control_samples, lipid_lookup)
            control_reactants = self._sum_lipid_values([reactant_key], control_samples, lipid_lookup)
            score = self._compute_ratio_zscore(
                disease_products, disease_reactants, control_products, control_reactants,
                alt=alt, paired=paired,
            )
            genes = list(reaction["genes"])
            # The curated FA enzyme set (ELOVL/SCD/FADS) is human, so tag the
            # genes with taxonomy 9606 for the frontend's human flag / hover.
            for gene in genes:
                self._record_gene_taxonomy(gene, "9606")
                self._record_gene_taxonomy_name(gene, "Homo sapiens")
            edges.append({
                "source_label": reactant,
                "target_label": product,
                "source_id": self._safe_node_id(reactant),
                "target_id": self._safe_node_id(product),
                "edge_id": self._safe_edge_id(reactant, product),
                "score": score,
                "genes": genes,
            })
        return edges

    def build_fa_graph(
        self,
        disease_group: str,
        control_group: str,
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
    ) -> Dict[str, Any]:
        resolved_dataset = self._get_dataset(dataset)
        edge_rows = self._fa_scored_edges(disease_group, control_group, mode, paired, resolved_dataset)
        node_map: Dict[str, Dict[str, Any]] = {}
        edges: List[Dict[str, Any]] = []
        for row in edge_rows:
            source_label = self._fa_display_name(row["source_label"])
            target_label = self._fa_display_name(row["target_label"])
            node_map.setdefault(row["source_id"], {"data": {"id": row["source_id"], "lm_id": "", "label": source_label, "name": source_label, "shape": "triangle"}})
            node_map.setdefault(row["target_id"], {"data": {"id": row["target_id"], "lm_id": "", "label": target_label, "name": target_label, "shape": "triangle"}})
            edges.append({
                "data": {
                    "id": row["edge_id"],
                    "source": row["source_id"],
                    "target": row["target_id"],
                    "weight": row["score"],
                    "color": "#24a19c" if row["score"] > 0 else "#A634C7",
                }
            })
        return {"nodes": list(node_map.values()), "edges": edges}

    def build_fa_table(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        limit: Optional[int] = None,
    ) -> Dict[str, Any]:
        resolved_dataset = self._get_dataset(dataset)
        edge_rows = self._fa_scored_edges(disease_group, control_group, mode, paired, resolved_dataset)
        significant = self._select_significant_edges(edge_rows, threshold, mode)
        rows: List[Dict[str, Any]] = []
        for edge in significant:
            rows.append({
                "data": {
                    "pathway": f"{self._fa_display_name(edge['source_label'])}&#8594;{self._fa_display_name(edge['target_label'])}",
                    "score": edge["score"],
                    "gene": self._merge_genes([edge["genes"]]),
                },
                "node_ids": [edge["source_id"], edge["target_id"]],
                "edge_ids": [edge["edge_id"]],
                "edge_scores": [edge["score"]],
            })
        rows.sort(key=lambda row: self._mode_rank_value(row["data"]["score"], mode), reverse=True)
        if limit is not None:
            rows = rows[:limit]
        return {"pathways": rows, "gene_uniprot": dict(self._gene_uniprot_lookup), "gene_taxonomy": {k: list(v) for k, v in self._gene_taxonomy_lookup.items()}, "gene_taxonomy_names": {k: list(v) for k, v in self._gene_taxonomy_name_lookup.items()}}

    def build_fa_highlight(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
    ) -> Dict[str, str]:
        table = self.build_fa_table(disease_group, control_group, threshold, mode=mode, paired=paired, dataset=dataset)
        return self._rows_to_highlight(table["pathways"])

    def _fa_payload_items(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        paired: bool,
        dataset: LipidDataset,
        *,
        graph_modes: Optional[Sequence[str]] = None,
        highlight_modes: Optional[Sequence[str]] = None,
        table_modes: Optional[Sequence[str]] = None,
    ) -> Dict[str, Any]:
        """Build the fa_* comparison payloads the frontend's Fatty acid view reads.

        Keys mirror the lipid keys minus the {level}_{family} segments, e.g.
        ``fa_<disease>_<control>_<mode>_<paired>.json`` (graph). Mode lists
        default to the full set; callers pass a scoped subset to match the lazy
        graph/tables split.
        """
        graph_modes = self.FA_GRAPH_MODES if graph_modes is None else graph_modes
        highlight_modes = self.FA_HIGHLIGHT_MODES if highlight_modes is None else highlight_modes
        table_modes = self.FA_TABLE_MODES if table_modes is None else table_modes

        paired_suffix = self._paired_suffix(paired)
        items: Dict[str, Any] = {}
        for mode in graph_modes:
            key = f"fa_{disease_group}_{control_group}_{mode}_{paired_suffix}.json"
            items[key] = self.build_fa_graph(disease_group, control_group, mode=mode, paired=paired, dataset=dataset)
        for mode in highlight_modes:
            key = f"fa_{disease_group}_{control_group}_{mode}_{threshold}_{paired_suffix}.json"
            items[key] = self.build_fa_highlight(disease_group, control_group, threshold, mode=mode, paired=paired, dataset=dataset)
        for mode in table_modes:
            key = f"fa_{disease_group}_{control_group}_{mode}_{threshold}_{paired_suffix}_tbl.json"
            items[key] = self.build_fa_table(
                disease_group, control_group, threshold, mode=mode, paired=paired, dataset=dataset,
                limit=(10 if mode.startswith("most_") else None),
            )
        return items

    def build_reaction_highlight(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        level: str = "class",
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
    ) -> Dict[str, str]:
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None or reaction_lookup is None:
            result_set, reaction_lookup = self.build_reaction_match_set(resolved_dataset)
        rows = self.build_reaction_table(
            disease_group=disease_group,
            control_group=control_group,
            threshold=threshold,
            level=level,
            mode=mode,
            paired=paired,
            dataset=resolved_dataset,
            result_set=result_set,
            reaction_lookup=reaction_lookup,
        )
        return self._rows_to_highlight(rows["pathways"])

    def build_reaction_table(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        level: str = "class",
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
        limit: Optional[int] = None,
    ) -> Dict[str, Any]:
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None or reaction_lookup is None:
            result_set, reaction_lookup = self.build_reaction_match_set(resolved_dataset)
        cache_key = (
            id(resolved_dataset),
            disease_group,
            control_group,
            threshold,
            level,
            mode,
            paired,
        )
        cached = self._reaction_table_cache.get(cache_key)
        if cached is None:
            edges = self._get_reaction_edges_cached(
                disease_group=disease_group,
                control_group=control_group,
                level=level,
                dataset=resolved_dataset,
                result_set=result_set,
                reaction_lookup=reaction_lookup,
                paired=paired,
                mode=mode,
            )
            selected_edges = self._select_significant_edges(edges, threshold, mode)
            rows: List[Dict[str, Any]] = []
            for edge in selected_edges:
                rows.append({
                    "data": {
                        "pathway": f"{edge['source_label']}&#8594;{edge['target_label']}",
                        "score": edge["score"],
                        "gene": self._merge_genes([edge["genes"]]),
                    },
                    "node_ids": [edge["source_id"], edge["target_id"]],
                    "edge_ids": [edge["edge_id"]],
                    "edge_scores": [edge["score"]],
                })

            rows.sort(key=lambda row: self._mode_rank_value(row["data"]["score"], mode), reverse=True)
            if mode in {"most_active", "most_suppressed"}:
                rows = self._most_significant_rows(rows, mode)
            if limit is not None:
                rows = rows[:limit]
            cached = {"pathways": rows}
            self._reaction_table_cache[cache_key] = cached
        rows = list(cached["pathways"])
        if limit is not None:
            rows = rows[:limit]
        return {"pathways": rows, "gene_uniprot": dict(self._gene_uniprot_lookup), "gene_taxonomy": {k: list(v) for k, v in self._gene_taxonomy_lookup.items()}, "gene_taxonomy_names": {k: list(v) for k, v in self._gene_taxonomy_name_lookup.items()}}

    def build_pathway_highlight(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        level: str = "class",
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
    ) -> Dict[str, str]:
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None or reaction_lookup is None:
            result_set, reaction_lookup = self.build_reaction_match_set(resolved_dataset)
        rows = self.build_pathway_table(
            disease_group=disease_group,
            control_group=control_group,
            threshold=threshold,
            level=level,
            mode=mode,
            paired=paired,
            dataset=resolved_dataset,
            result_set=result_set,
            reaction_lookup=reaction_lookup,
        )
        return self._rows_to_highlight(rows["pathways"])

    def build_pathway_table(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        level: str = "class",
        mode: str = "active",
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
        limit: Optional[int] = None,
    ) -> Dict[str, Any]:
        resolved_dataset = self._get_dataset(dataset)
        if result_set is None or reaction_lookup is None:
            result_set, reaction_lookup = self.build_reaction_match_set(resolved_dataset)
        cache_key = (
            id(resolved_dataset),
            disease_group,
            control_group,
            threshold,
            level,
            mode,
            paired,
        )
        cached = self._pathway_table_cache.get(cache_key)
        if cached is None:
            edges = [
                edge
                for edge in self._get_reaction_edges_cached(
                    disease_group=disease_group,
                    control_group=control_group,
                    level=level,
                    dataset=resolved_dataset,
                    result_set=result_set,
                    reaction_lookup=reaction_lookup,
                    paired=paired,
                    mode=mode,
                )
                if edge["pathway_keys"]
            ]
            rows = self._pathway_chain_rows(edges, subset="pathway", p_value=threshold, mode=mode)
            if mode in {"most_active", "most_suppressed"}:
                rows = self._most_significant_rows(rows, mode)
            cached = {"pathways": rows}
            self._pathway_table_cache[cache_key] = cached
        rows = list(cached["pathways"])
        if limit is not None:
            rows = rows[:limit]
        return {"pathways": rows, "gene_uniprot": dict(self._gene_uniprot_lookup), "gene_taxonomy": {k: list(v) for k, v in self._gene_taxonomy_lookup.items()}, "gene_taxonomy_names": {k: list(v) for k, v in self._gene_taxonomy_name_lookup.items()}}

    def _edge_reaction_details(
        self,
        result: ReactionMatchResult,
        reaction_lookup: Dict[str, List[ReactionData]],
    ) -> List[Dict[str, Any]]:
        """Describe the database reactions behind one subclass (class-level) edge.

        Shown in the edge-click modal of the subclass graph: one entry per
        reaction with its equation, Rhea ids, EC numbers, genes (with taxonomy
        names for the tooltip) and WikiPathways pathways.
        """
        reactions: List[Dict[str, Any]] = []
        seen_reactions = set()
        for reaction in reaction_lookup.get(result.reaction_key, []) or []:
            identity = reaction.reaction_id if reaction.reaction_id is not None else id(reaction)
            if identity in seen_reactions:
                continue
            seen_reactions.add(identity)

            reactant_names = [c.display_name() for c in reaction.reactants]
            product_names = [c.display_name() for c in reaction.products]

            ec_numbers: List[Dict[str, str]] = []
            seen_ec = set()
            for protein in getattr(reaction, "proteins", []) or []:
                if not isinstance(protein, dict):
                    continue
                ec = str(protein.get("ec_number") or "").strip()
                if not ec or ec in seen_ec:
                    continue
                seen_ec.add(ec)
                ec_numbers.append({"ec_number": ec, "description": str(protein.get("description") or "").strip()})

            # Orthologs differ only by case (SGMS2 / Sgms2): keep the first
            # spelling and merge the organisms of every variant.
            genes_by_key: Dict[str, Dict[str, Any]] = {}
            for symbol in self._get_reaction_gene_symbols(reaction):
                gene = genes_by_key.setdefault(symbol.lower(), {"symbol": symbol, "taxonomy": []})
                for name in self._gene_taxonomy_name_lookup.get(symbol, []):
                    if name not in gene["taxonomy"]:
                        gene["taxonomy"].append(name)
            genes = list(genes_by_key.values())

            pathways: List[Dict[str, str]] = []
            seen_pathways = set()
            for entry in getattr(reaction, "pathways", []) or []:
                if not isinstance(entry, dict):
                    continue
                name = str(entry.get("pathway_name") or entry.get("name") or "").strip()
                if not name or name in seen_pathways:
                    continue
                seen_pathways.add(name)
                pathways.append({
                    "name": name,
                    "wikipathways_id": str(entry.get("wikipathways_id") or "").strip(),
                })

            reactions.append({
                "reaction_id": reaction.reaction_id,
                "name": reaction.reaction_name or " + ".join(reactant_names) + " -> " + " + ".join(product_names),
                "reactants": reactant_names,
                "products": product_names,
                "rhea_ids": reaction.list_rhea_ids(),
                "ec_numbers": ec_numbers,
                "genes": genes,
                "pathways": pathways,
            })
        return reactions

    def build_edge_details(
        self,
        level: str = "class",
        dataset: Optional[LipidDataset] = None,
        result_set: Optional[PathwayReactionSet] = None,
        reaction_lookup: Optional[Dict[str, List[ReactionData]]] = None,
    ) -> Dict[str, Dict[str, Any]]:
        resolved_dataset = self._get_dataset(dataset)
        resolved_result_set = result_set
        if resolved_result_set is None or reaction_lookup is None:
            built_set, built_lookup = self.build_reaction_match_set(resolved_dataset)
            if resolved_result_set is None:
                resolved_result_set = built_set
            if reaction_lookup is None:
                reaction_lookup = built_lookup
        lipid_lookup = self._build_lipid_lookup(resolved_dataset)
        by_headgroup = resolved_dataset.get_structures_by_headgroup()
        details: Dict[str, Dict[str, str]] = {}

        for result in resolved_result_set.results.values():
            if not result.has_pairs:
                continue

            selected_reactants = sorted({self._display_name_for_structure(pair.reactant, lipid_lookup) for pair in result.pairs})
            selected_products = sorted({self._display_name_for_structure(pair.product, lipid_lookup) for pair in result.pairs})
            reactant_pool = sorted({self._display_name_for_structure(structure, lipid_lookup) for structure in by_headgroup.get(result.class_reaction.reactant_class, [])})
            product_pool = sorted({self._display_name_for_structure(structure, lipid_lookup) for structure in by_headgroup.get(result.class_reaction.product_class, [])})
            edge_key = ",".join(
                [
                    self._safe_node_id(result.class_reaction.reactant_class),
                    self._safe_node_id(result.class_reaction.product_class),
                ]
            )
            details[edge_key] = {
                "non_selected_re": ",".join([name for name in reactant_pool if name not in selected_reactants]),
                "selected_re": ",".join(selected_reactants),
                "non_selected_pro": ",".join([name for name in product_pool if name not in selected_products]),
                "selected_pro": ",".join(selected_products),
                "reactions": self._edge_reaction_details(result, reaction_lookup),
                # Matched species-level conversions behind this class edge, for
                # the species graph in the edge-click modal: [reactant, product].
                "species_pairs": sorted({
                    (
                        self._display_name_for_structure(pair.reactant, lipid_lookup),
                        self._display_name_for_structure(pair.product, lipid_lookup),
                    )
                    for pair in result.pairs
                }),
            }

            if level == "species":
                for pair in result.pairs:
                    reactant_label = self._display_name_for_structure(pair.reactant, lipid_lookup)
                    product_label = self._display_name_for_structure(pair.product, lipid_lookup)
                    pair_key = ",".join(
                        [
                            self._safe_node_id(reactant_label),
                            self._safe_node_id(product_label),
                        ]
                    )
                    # A named-compound class edge (Ergosta-tetraenol ->
                    # Ergosterol) has the same key as its one species pair;
                    # keep the class entry, which also carries the reactions
                    # and species_pairs, instead of overwriting it.
                    if pair_key in details:
                        continue
                    details[pair_key] = {
                        "non_selected_re": "",
                        "selected_re": reactant_label,
                        "non_selected_pro": "",
                        "selected_pro": product_label,
                    }

        return details

    # Modes used for each payload kind (kept in one place so the lazy/scoped
    # builder and the full build stay in sync).
    GRAPH_MODES: ClassVar[Tuple[str, ...]] = ("active", "suppressed")
    HIGHLIGHT_MODES: ClassVar[Tuple[str, ...]] = ("active", "suppressed", "most_active", "most_suppressed")
    TABLE_MODES: ClassVar[Tuple[str, ...]] = ("active", "suppressed", "most_active", "most_suppressed")
    FAMILIES: ClassVar[Tuple[str, ...]] = ("reaction", "pathway")
    LEVELS: ClassVar[Tuple[str, ...]] = ("class", "species")

    def _comparison_payload_items(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        paired: bool,
        dataset: LipidDataset,
        result_set: PathwayReactionSet,
        reaction_lookup: Dict[str, List[ReactionData]],
        *,
        families: Sequence[str],
        levels: Sequence[str],
        graph_modes: Sequence[str],
        highlight_modes: Sequence[str],
        table_modes: Sequence[str],
    ) -> Dict[str, Any]:
        """Build a (possibly scoped) subset of comparison payloads.

        Key strings are identical to the full bundle so the frontend and the
        bundle readers can look them up unchanged. Passing the full families /
        levels / modes reproduces the legacy 40-payload bundle exactly.
        """
        paired_suffix = self._paired_suffix(paired)
        graph_fn = {"reaction": self.build_reaction_graph, "pathway": self.build_pathway_graph}
        highlight_fn = {"reaction": self.build_reaction_highlight, "pathway": self.build_pathway_highlight}
        table_fn = {"reaction": self.build_reaction_table, "pathway": self.build_pathway_table}

        items: Dict[str, Any] = {}
        for family in families:
            for level in levels:
                for mode in graph_modes:
                    key = f"lp_{level}_{family}_{disease_group}_{control_group}_{mode}_{paired_suffix}.json"
                    items[key] = graph_fn[family](
                        disease_group, control_group, level=level, mode=mode, paired=paired,
                        dataset=dataset, result_set=result_set, reaction_lookup=reaction_lookup,
                    )
                for mode in highlight_modes:
                    key = f"lp_{level}_{family}_{disease_group}_{control_group}_{mode}_{threshold}_{paired_suffix}.json"
                    items[key] = highlight_fn[family](
                        disease_group, control_group, threshold, level=level, mode=mode, paired=paired,
                        dataset=dataset, result_set=result_set, reaction_lookup=reaction_lookup,
                    )
                for mode in table_modes:
                    key = f"lp_{level}_{family}_{disease_group}_{control_group}_{mode}_{threshold}_{paired_suffix}_tbl.json"
                    items[key] = table_fn[family](
                        disease_group, control_group, threshold, level=level, mode=mode, paired=paired,
                        dataset=dataset, result_set=result_set, reaction_lookup=reaction_lookup,
                        limit=(10 if mode.startswith("most_") else None),
                    )
        return items

    def build_view_payloads(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        paired: bool,
        dataset: LipidDataset,
        result_set: PathwayReactionSet,
        reaction_lookup: Dict[str, List[ReactionData]],
        *,
        scope: str,
        family: str,
        level: str,
    ) -> Dict[str, Any]:
        """Build only the payloads a single view needs.

        - scope="graph": graphs + highlights for the given (family, level) and
          every mode, so toggling Active/Suppressed/Most* and filtering (which
          reuses the graph key) all hit the bundle without rebuilding.
        - scope="tables": the ranked tables for the given family across both
          levels and every mode (the table panel pulls all of these).
        """
        if scope == "tables":
            items = self._comparison_payload_items(
                disease_group, control_group, threshold, paired, dataset, result_set, reaction_lookup,
                families=[family], levels=list(self.LEVELS),
                graph_modes=[], highlight_modes=[], table_modes=list(self.TABLE_MODES),
            )
            # The Fatty acid view is family/level-independent; its tables are
            # pulled by the same "tables" scope, so build them alongside.
            items.update(self._fa_payload_items(
                disease_group, control_group, threshold, paired, dataset,
                graph_modes=[], highlight_modes=[],
            ))
            return items
        items = self._comparison_payload_items(
            disease_group, control_group, threshold, paired, dataset, result_set, reaction_lookup,
            families=[family], levels=[level],
            graph_modes=list(self.GRAPH_MODES), highlight_modes=list(self.HIGHLIGHT_MODES), table_modes=[],
        )
        # FA graph + highlight payloads ride along with the "graph" scope so the
        # Fatty acid view resolves without a dedicated build request.
        items.update(self._fa_payload_items(
            disease_group, control_group, threshold, paired, dataset,
            table_modes=[],
        ))
        return items

    def merge_comparison_bundle(
        self,
        output_path: Union[str, Path],
        disease_group: str,
        control_group: str,
        threshold: float,
        paired: bool,
        new_payloads: Dict[str, Any],
    ) -> Path:
        """Merge freshly built payloads into the session's comparison bundle.

        If the on-disk bundle belongs to a different comparison, its payloads
        are discarded so a bundle never mixes pairs/thresholds/pairing modes.
        """
        output_dir = self._get_output_dir(output_path)
        bundle_path = output_dir / self.COMPARISON_BUNDLE_NAME
        # `legacy` is part of the comparison identity: the payload keys do not
        # encode it, and compute_pathway.php reads it back from this metadata to
        # name the comparison_cache file it saves the bundle under.
        metadata = {
            "disease_group": disease_group,
            "control_group": control_group,
            "threshold": threshold,
            "paired": paired,
            "legacy": bool(self.legacy_substrate_consumption),
            "facoa_from_measured_fa": bool(self.facoa_from_measured_fa),
        }

        # The frontend fires graph and table reads concurrently, so multiple
        # build-view processes may merge into the same bundle at once. Serialize
        # the read-modify-write with an exclusive file lock so no merge is lost.
        lock_path = bundle_path.parent / (bundle_path.name + ".lock")
        lock_path.parent.mkdir(parents=True, exist_ok=True)
        with open(lock_path, "w", encoding="utf-8") as lock_handle:
            try:
                fcntl.flock(lock_handle, fcntl.LOCK_EX)
            except OSError:
                logger.warning("Could not acquire bundle lock %s; proceeding without it", lock_path, exc_info=True)

            payloads: Dict[str, Any] = {}
            if bundle_path.exists():
                try:
                    existing = json.loads(bundle_path.read_text(encoding="utf-8"))
                except Exception:
                    existing = None
                if isinstance(existing, dict) and existing.get("metadata") == metadata and isinstance(existing.get("payloads"), dict):
                    payloads = existing["payloads"]

            payloads.update(new_payloads)
            bundle_path.write_text(json.dumps({"metadata": metadata, "payloads": payloads}, indent=2), encoding="utf-8")
        return bundle_path

    def build_and_merge_view(
        self,
        output_path: Union[str, Path],
        disease_group: str,
        control_group: str,
        threshold: float,
        paired: bool,
        *,
        scope: str,
        family: str,
        level: str,
        dataset: Optional[LipidDataset] = None,
    ) -> Dict[str, Any]:
        """Lazily build one view's payloads (reusing the cached match set) and
        merge them into the comparison bundle."""
        resolved_dataset = self._get_dataset(dataset)
        output_dir = self._get_output_dir(output_path)
        result_set, reaction_lookup = self._load_or_build_match_set(output_dir, resolved_dataset)
        items = self.build_view_payloads(
            disease_group, control_group, threshold, paired,
            resolved_dataset, result_set, reaction_lookup,
            scope=scope, family=family, level=level,
        )
        self.merge_comparison_bundle(output_path, disease_group, control_group, threshold, paired, items)
        return items

    def _build_comparison_payloads(
        self,
        disease_group: str,
        control_group: str,
        threshold: float,
        paired: bool,
        dataset: LipidDataset,
        result_set: PathwayReactionSet,
        reaction_lookup: Dict[str, List[ReactionData]],
    ) -> Dict[str, Any]:
        items = self._comparison_payload_items(
            disease_group, control_group, threshold, paired, dataset, result_set, reaction_lookup,
            families=list(self.FAMILIES), levels=list(self.LEVELS),
            graph_modes=list(self.GRAPH_MODES), highlight_modes=list(self.HIGHLIGHT_MODES), table_modes=list(self.TABLE_MODES),
        )
        items.update(self._fa_payload_items(disease_group, control_group, threshold, paired, dataset))
        return items

    def _build_edge_detail_payloads(
        self,
        dataset: LipidDataset,
        result_set: PathwayReactionSet,
        reaction_lookup: Dict[str, List[ReactionData]],
    ) -> Dict[str, Any]:
        payloads: Dict[str, Any] = {}
        payloads.update({
            f"{name}.json": payload
            for name, payload in self.build_edge_details(
                level="class", dataset=dataset, result_set=result_set, reaction_lookup=reaction_lookup,
            ).items()
            if not name.endswith(".json")
        })
        payloads.update({
            f"{name}.json": payload
            for name, payload in self.build_edge_details(
                level="species", dataset=dataset, result_set=result_set, reaction_lookup=reaction_lookup,
            ).items()
            if not name.endswith(".json")
        })
        return payloads

    def _cleanup_generated_json_files(self, output_dir: Path) -> None:
        preserved = {"summary.json", "msg1.json", "msg2.json"}
        for file_path in output_dir.glob("*.json"):
            if file_path.name in preserved:
                continue
            file_path.unlink(missing_ok=True)

    def export_reaction_files(
        self,
        output_path: Union[str, Path],
        disease_group: str,
        control_group: str,
        threshold: float = 0.05,
        paired: bool = False,
        dataset: Optional[LipidDataset] = None,
        lazy: bool = False,
    ) -> Dict[str, str]:
        """Write the comparison-independent assets (reaction/pathway trees and
        edge details) plus the comparison bundle.

        When ``lazy`` is True the comparison bundle is written as a skeleton
        (metadata + empty ``payloads``); the per-view payloads are then built on
        demand via :meth:`build_and_merge_view`. This keeps the initial export
        fast and is what the web flow uses. Direct callers (and tests) get the
        full 40-payload bundle by default.
        """
        resolved_dataset = self._get_dataset(dataset)
        output_dir = self._get_output_dir(output_path)
        result_set, reaction_lookup = self._load_or_build_match_set(output_dir, resolved_dataset)
        written_files: Dict[str, str] = {}

        self._cleanup_generated_json_files(output_dir)

        payloads: Dict[str, Any] = {
            "lp_class_reaction.json": self.build_reaction_tree(level="class", dataset=resolved_dataset, result_set=result_set),
            "lp_species_reaction.json": self.build_reaction_tree(level="species", dataset=resolved_dataset, result_set=result_set),
            "lp_class_pathway.json": self.build_pathway_tree(level="class", dataset=resolved_dataset, result_set=result_set, reaction_lookup=reaction_lookup),
            "lp_species_pathway.json": self.build_pathway_tree(level="species", dataset=resolved_dataset, result_set=result_set, reaction_lookup=reaction_lookup),
        }

        edge_detail_payloads = self._build_edge_detail_payloads(
            dataset=resolved_dataset,
            result_set=result_set,
            reaction_lookup=reaction_lookup,
        )
        comparison_payloads = {} if lazy else self._build_comparison_payloads(
            disease_group=disease_group,
            control_group=control_group,
            threshold=threshold,
            paired=paired,
            dataset=resolved_dataset,
            result_set=result_set,
            reaction_lookup=reaction_lookup,
        )

        for file_name, payload in payloads.items():
            file_path = output_dir / file_name
            with file_path.open("w", encoding="utf-8") as handle:
                json.dump(payload, handle, indent=2)
            written_files[file_name] = str(file_path)

        bundle_path = output_dir / self.COMPARISON_BUNDLE_NAME
        with bundle_path.open("w", encoding="utf-8") as handle:
            json.dump(
                {
                    "metadata": {
                        "disease_group": disease_group,
                        "control_group": control_group,
                        "threshold": threshold,
                        "paired": paired,
                        "legacy": bool(self.legacy_substrate_consumption),
                        "facoa_from_measured_fa": bool(self.facoa_from_measured_fa),
                    },
                    "payloads": comparison_payloads,
                },
                handle,
                indent=2,
            )
        written_files[self.COMPARISON_BUNDLE_NAME] = str(bundle_path)

        edge_bundle_path = output_dir / self.EDGE_DETAILS_BUNDLE_NAME
        with edge_bundle_path.open("w", encoding="utf-8") as handle:
            json.dump(
                {
                    "payloads": edge_detail_payloads,
                },
                handle,
                indent=2,
            )
        written_files[self.EDGE_DETAILS_BUNDLE_NAME] = str(edge_bundle_path)

        return written_files
