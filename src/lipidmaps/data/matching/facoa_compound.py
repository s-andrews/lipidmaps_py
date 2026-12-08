"""
FACoA compound addition reaction matcher.

Handles reactions where a fatty acyl-CoA is added to a lipid,
e.g., DG -> TG, LPC -> PC, MAG -> DAG.
"""

from typing import List

from ..models.species_reaction import (
    ClassReaction,
    ReactionMatchResult,
    ReactionType,
)
from ..utils.chain_parser import AcylChain, LipidStructure, StructureLevel
from .base import MatcherContext, ReactionMatcher


class FACoACompoundMatcher(ReactionMatcher):
    """Matches pairs where an FACoA is added to form product.
    FACoA shorthand is CoA 
    For DG 34:1 + CoA 16:0 -> TG 50:1:
    1. Product must have more carbons than reactant
    2. Difference (50-34=16, 1-1=0) must match an available FACoA
    3. CoA 16:0 must exist in the dataset
    
    Corresponds to R's `is_valid_reaction()` with acyl_add=TRUE.
    """
    
    @property
    def reaction_type(self) -> ReactionType:
        return ReactionType.FACOA_ADDITION
    
    def match(
        self,
        class_reaction: ClassReaction,
        context: MatcherContext,
    ) -> ReactionMatchResult:
        """Find pairs where reactant gains FACoA to form product."""
        
        reactants = context.get_species(class_reaction.reactant_class)
        products = context.get_species(class_reaction.product_class)
        
        result = self._create_result(class_reaction, reactants, products)
        result.available_facoa = set(context.facoa_species.keys())
        
        if not reactants or not products:
            return result
        
        # For each reactant, find products that differ by an available FACoA
        for reactant in reactants:
            for product in products:
                # Product must be larger (chain added)
                if product.total_carbons <= reactant.total_carbons:
                    continue
                
                carbon_diff, bond_diff = self._get_chain_difference(product, reactant)
                
                # Check if we have an FACoA matching this difference
                if carbon_diff <= 0 or bond_diff < 0:
                    continue
                
                facoa = context.facoa_for_difference(carbon_diff, bond_diff)
                if facoa is not None:
                    pair = self._create_pair(
                        reactant, product, class_reaction,
                        required_compound=facoa
                    )
                    result.pairs.append(pair)
        
        result.pairs_matched = len(result.pairs)
        return result


class FACoACompoundMatcherFullStructure(ReactionMatcher):
    """FACoA addition matcher with full structure awareness.
    
    When lipids have full structure (LPC(16:0) + FACoA(18:1) -> PC(16:0_18:1)),
    we can verify the product contains both the original chain and the added FACoA.
    """
    
    @property
    def reaction_type(self) -> ReactionType:
        return ReactionType.FACOA_ADDITION
    
    def match(
        self,
        class_reaction: ClassReaction,
        context: MatcherContext,
    ) -> ReactionMatchResult:
        """Match using full chain information when available."""
        
        reactants = context.get_species(class_reaction.reactant_class)
        products = context.get_species(class_reaction.product_class)
        
        result = self._create_result(class_reaction, reactants, products)
        result.available_facoa = set(context.facoa_species.keys())
        
        if not reactants or not products:
            return result
        
        for reactant in reactants:
            matches = self._find_facoa_addition_matches(reactant, products, context)
            for product, facoa in matches:
                pair = self._create_pair(
                    reactant, product, class_reaction,
                    required_compound=facoa
                )
                result.pairs.append(pair)
        
        result.pairs_matched = len(result.pairs)
        return result
    
    def _find_facoa_addition_matches(
        self,
        reactant: LipidStructure,
        products: List[LipidStructure],
        context: MatcherContext,
    ) -> List[tuple[LipidStructure, AcylChain]]:
        """Find products that can result from FACoA addition to reactant."""
        matches = []
        
        # If product has full structure, check if it contains reactant's chains + FACoA
        for product in products:
            if product.total_carbons <= reactant.total_carbons:
                continue
            
            carbon_diff = product.total_carbons - reactant.total_carbons
            bond_diff = product.total_double_bonds - reactant.total_double_bonds
            
            if carbon_diff <= 0 or bond_diff < 0:
                continue
            
            # Check if FACoA exists for this difference
            facoa = context.facoa_for_difference(carbon_diff, bond_diff)
            if facoa is None:
                continue
            
            # A product that lists its chains must actually carry the added
            # acyl chain; a sum-composition product ("PC 34:1") only has the
            # totals to go on, which were checked above.
            if product.level == StructureLevel.FULL:
                if self._chains_compatible(reactant.chains, product.chains, facoa):
                    matches.append((product, facoa))
            else:
                matches.append((product, facoa))

        return matches

    @staticmethod
    def _chains_compatible(
        reactant_chains: List[AcylChain],
        product_chains: List[AcylChain],
        added_chain: AcylChain,
    ) -> bool:
        """Whether a full-structure product is reactant chains + the added acyl chain.

        Mirror of the FA-release full-structure rule: one occurrence of the
        added chain is removed from the product (``TG 16:0_18:1_18:1`` + CoA
        18:1 leaves ``16:0, 18:1``) and what remains must be the reactant's
        chains, compared order-independently. ``0:0`` placeholders
        (``LPC 16:0/0:0``) are ignored. When the reactant is only a sum
        composition (``DG 34:1`` parses to the single pseudo-chain ``34:1``)
        the remaining chains cannot be compared one by one; their totals
        already equal the reactant's, so the pair is kept.

        Legacy R (``get_reaction_fa_coa_full``) builds the exact name
        ``Pro(<reactant chains>_<facoa>)`` instead, which also rejects
        ``LPC 16:0 -> PC 17:0_17:1`` but misses ``LPC 18:1 + CoA 16:0 ->
        PC 16:0_18:1`` because of chain order.
        """
        def real(chains: List[AcylChain]) -> List[str]:
            return [c.notation for c in chains if c.carbons or c.double_bonds]

        remaining = real(product_chains)
        if added_chain.notation not in remaining:
            return False
        remaining.remove(added_chain.notation)  # one occurrence only

        reactant = real(reactant_chains)
        if len(reactant) != len(remaining):
            return True
        return sorted(reactant) == sorted(remaining)
