"""
Same-structure reaction matcher.

Handles reactions where the acyl chains remain unchanged,
e.g., PC -> PA, PE -> PC, PA -> DG.
"""

from typing import Dict, List, Tuple

from ..models.species_reaction import (
    ClassReaction,
    ReactionMatchResult,
    ReactionType,
)
from ..utils.chain_parser import LipidStructure, StructureLevel
from .base import MatcherContext, ReactionMatcher


class SameStructureMatcher(ReactionMatcher):
    """Matches species pairs where the acyl chains are carried over unchanged.

    Headgroup-modifying reactions (PC -> PA, PE -> PC, PA -> DG, Cer -> SM, ...)
    do not touch the acyl chains, so the product must carry the reactant's chains.

    Mirrors legacy R ``get_reaction_same_struct()`` (lib_parse_data.r):

    - Both species fully annotated (e.g. ``PC 16:0_18:1`` / ``Cer d18:1/16:0``):
      the individual chains must be identical, in the listed order, including
      ether modifiers (``O-``/``P-``) and, for sphingolipids, the sphingoid
      backbone. ``PC 16:0_18:1 -> PA 16:0_18:1`` matches; ``PA 17:0_17:1`` does
      not, even though the totals agree.
    - Either species only at sum composition (e.g. ``PA 34:1``): compare total
      carbons / double bonds. R collapses the full-structure side to its sum
      composition (``get_sum_composition``) in this situation, which is
      equivalent.

    Prefer exact matches (``prefer_exact=True``, the default): a totals-only
    pair that links a full-structure species to a sum-composition species is
    dropped when that full-structure species already has an exact chain match
    in the same reaction. ``PC 16:0_18:1 -> PA 16:0_18:1`` then excludes
    ``PC 16:0_18:1 -> PA 34:1`` (and, symmetrically, ``PC 34:1 -> PA 16:0_18:1``),
    because the headgroup swap can only yield the identical-chain product, and
    the sum-level row either re-counts that molecule or holds other isomers the
    reactant cannot make. Full species with no exact partner still fall back to
    totals, and sum-to-sum pairs are unaffected. This differs from legacy R,
    which decides full vs sum per class rather than per pair.

    No FA/FACoA compound is required.
    """

    def __init__(self, prefer_exact: bool = True):
        self.prefer_exact = prefer_exact

    @property
    def reaction_type(self) -> ReactionType:
        return ReactionType.SAME_STRUCTURE

    @staticmethod
    def _has_chain_detail(species: LipidStructure) -> bool:
        """True when the species lists its individual chains (full structure)."""
        return species.level == StructureLevel.FULL and bool(species.chains)

    @staticmethod
    def _chain_key(species: LipidStructure) -> Tuple:
        """Ordered chain identity (plus sphingoid backbone) for exact matching."""
        backbone = None
        if species.backbone is not None:
            backbone = (
                species.backbone.prefix,
                species.backbone.carbons,
                species.backbone.double_bonds,
            )
        return backbone, tuple(chain.notation for chain in species.chains)

    @classmethod
    def chains_carried_over(cls, reactant: LipidStructure, product: LipidStructure) -> bool:
        """Whether ``product`` can be ``reactant`` with only the headgroup changed."""
        if cls._has_chain_detail(reactant) and cls._has_chain_detail(product):
            return cls._chain_key(reactant) == cls._chain_key(product)
        return (reactant.total_carbons == product.total_carbons and
                reactant.total_double_bonds == product.total_double_bonds)

    def match(
        self,
        class_reaction: ClassReaction,
        context: MatcherContext,
    ) -> ReactionMatchResult:
        """Find pairs where the product carries the reactant's chains unchanged."""

        reactants = context.get_species(class_reaction.reactant_class)
        products = context.get_species(class_reaction.product_class)

        result = self._create_result(class_reaction, reactants, products)

        if not reactants or not products:
            return result

        # Index products by total composition; chain identity is then checked
        # within each bucket (identical chains imply identical totals).
        products_by_composition: Dict[Tuple[int, int], List[LipidStructure]] = {}
        for prod in products:
            key = (prod.total_carbons, prod.total_double_bonds)
            products_by_composition.setdefault(key, []).append(prod)

        candidates: List[Tuple[LipidStructure, LipidStructure]] = []
        for reactant in reactants:
            key = (reactant.total_carbons, reactant.total_double_bonds)
            for product in products_by_composition.get(key, []):
                if self.chains_carried_over(reactant, product):
                    candidates.append((reactant, product))

        if self.prefer_exact:
            candidates = self._drop_superseded_fallbacks(candidates)

        for reactant, product in candidates:
            result.pairs.append(self._create_pair(reactant, product, class_reaction))

        result.pairs_matched = len(result.pairs)
        return result

    @classmethod
    def _drop_superseded_fallbacks(
        cls, candidates: List[Tuple[LipidStructure, LipidStructure]]
    ) -> List[Tuple[LipidStructure, LipidStructure]]:
        """Drop full<->sum totals-only pairs whose full side has an exact chain match."""
        exact_reactants = set()
        exact_products = set()
        for reactant, product in candidates:
            if cls._has_chain_detail(reactant) and cls._has_chain_detail(product):
                exact_reactants.add(id(reactant))
                exact_products.add(id(product))

        kept = []
        for reactant, product in candidates:
            r_full = cls._has_chain_detail(reactant)
            p_full = cls._has_chain_detail(product)
            if r_full and not p_full and id(reactant) in exact_reactants:
                continue
            if p_full and not r_full and id(product) in exact_products:
                continue
            kept.append((reactant, product))
        return kept


class DesaturationMatcher(ReactionMatcher):
    """Matches desaturation reactions (dhCer -> Cer, dhSM -> SM).
    
    These are similar to same-structure but involve adding a double bond
    to the sphingoid backbone.
    """
    
    @property
    def reaction_type(self) -> ReactionType:
        return ReactionType.DESATURATION
    
    def match(
        self,
        class_reaction: ClassReaction,
        context: MatcherContext,
    ) -> ReactionMatchResult:
        """Match desaturation pairs.
        
        For dhCer(d18:0/16:0) -> Cer(d18:1/16:0):
        - Same FA chain
        - Product backbone has +1 double bond
        """
        reactants = context.get_species(class_reaction.reactant_class)
        products = context.get_species(class_reaction.product_class)
        
        result = self._create_result(class_reaction, reactants, products)
        
        if not reactants or not products:
            return result
        
        # For desaturation, we need to match:
        # - Same total carbons
        # - Product has +1 bond (the desaturation)
        for reactant in reactants:
            for product in products:
                # Same carbons, product has one more double bond
                if (reactant.total_carbons == product.total_carbons and
                    product.total_double_bonds == reactant.total_double_bonds + 1):
                    
                    # Additional check: if we have full structure info,
                    # the difference should be in the backbone, not FA
                    if reactant.backbone and product.backbone:
                        # Check backbone differs by 1 bond
                        if product.backbone.double_bonds != reactant.backbone.double_bonds + 1:
                            continue
                    
                    pair = self._create_pair(reactant, product, class_reaction)
                    result.pairs.append(pair)
        
        result.pairs_matched = len(result.pairs)
        return result
