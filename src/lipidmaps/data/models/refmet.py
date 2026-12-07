import logging
import os
from time import perf_counter
from typing import List, Dict, Optional, Union, Any
import requests
from .base import LipidmapsBaseModel
from ...http_utils import post_with_retry
from ...config import LMSD_REACTIONS_BASE_URL

logger = logging.getLogger(__name__)


class RefMetResult(LipidmapsBaseModel):
    input_name: Optional[str] = None
    standardized_name: Optional[str] = None
    lm_id: Optional[str] = None
    sub_class: Optional[str] = None
    formula: Optional[str] = None
    exact_mass: Optional[float] = None
    super_class: Optional[str] = None
    main_class: Optional[str] = None
    chebi_id: Optional[str] = None
    kegg_id: Optional[str] = None
    refmet_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return self.model_dump()


class RefMet:
    # Same host as the reactions API; set LMSD_REACTIONS_BASE_URL to point at a local site.
    MWBaseURL = f"{LMSD_REACTIONS_BASE_URL.rstrip('/')}/api/refmet/names"
    DEFAULT_TIMEOUT_SECONDS = 30.0
    DEFAULT_BATCH_SIZE = 100

    @staticmethod
    def _get_timeout_seconds() -> float:
        raw = os.getenv("REFMET_TIMEOUT_SECONDS")
        if not raw:
            return RefMet.DEFAULT_TIMEOUT_SECONDS
        try:
            timeout = float(raw)
            if timeout <= 0:
                raise ValueError
            return timeout
        except ValueError:
            logger.warning(
                "Invalid REFMET_TIMEOUT_SECONDS=%r; using default %.1fs",
                raw,
                RefMet.DEFAULT_TIMEOUT_SECONDS,
            )
            return RefMet.DEFAULT_TIMEOUT_SECONDS

    @staticmethod
    def _get_batch_size() -> int:
        raw = os.getenv("REFMET_BATCH_SIZE")
        if not raw:
            return RefMet.DEFAULT_BATCH_SIZE
        try:
            batch_size = int(raw)
            if batch_size <= 0:
                raise ValueError
            return batch_size
        except ValueError:
            logger.warning(
                "Invalid REFMET_BATCH_SIZE=%r; using default %d",
                raw,
                RefMet.DEFAULT_BATCH_SIZE,
            )
            return RefMet.DEFAULT_BATCH_SIZE

    @staticmethod
    def _validate_metabolite_names_batch(
        metabolite_names: List[str], timeout_seconds: float
    ) -> Union[List[RefMetResult], Dict[str, Any]]:
        data = {"metabolite_name": "\n".join(metabolite_names)}
        started_at = perf_counter()
        try:
            logger.info(
                "Fetching RefMet annotations for %s metabolites from API",
                len(metabolite_names),
            )
            response = post_with_retry(
                RefMet.MWBaseURL,
                data=data,
                timeout=timeout_seconds,
            )
            if response.status_code == 401:
                msg = (
                    "RefMet API rejected the request (401): a LIPID MAPS download token is "
                    "required or invalid. Set LIPIDMAPS_DOWNLOAD_TOKEN in your environment "
                    "or in a git-ignored .env file."
                )
                logger.error(msg)
                return {"error": msg}
            response.raise_for_status()
        except requests.RequestException as e:
            elapsed = perf_counter() - started_at
            logger.error(
                "RefMet API call failed after %.3fs: %s",
                elapsed,
                e,
            )
            # Return empty list on failure
            return {"error": str(e)}

        elapsed = perf_counter() - started_at
        content_length = len(response.content or b"")
        logger.info(
            "RefMet API fetched %s bytes in %.3fs for %s metabolites",
            content_length,
            elapsed,
            len(metabolite_names),
        )

        lines = [ln for ln in response.text.splitlines() if ln.strip()]
        if not lines or len(lines) < 2:
            logger.warning("RefMet returned empty response")
            return []

        header = lines[0].split("\t")

        def idx(name: str) -> Optional[int]:
            return header.index(name) if name in header else None

        input_idx = idx("Input name")
        standardized_idx = idx("Standardized name")
        lm_id_idx = idx("LM_ID")
        formula_idx = idx("Formula")
        exact_mass_idx = idx("Exact mass")
        super_class_idx = idx("Super class")
        main_class_idx = idx("Main class")
        sub_class_idx = idx("Sub class")
        chebi_id_idx = idx("ChEBI_ID")
        kegg_id_idx = idx("KEGG_ID")
        refmet_id_idx = idx("RefMet_ID")

        refmet_results: List[RefMetResult] = []
        lookup: Dict[str, RefMetResult] = {}

        for line in lines[1:]:
            fields = line.split("\t")
            input_name = (
                fields[input_idx]
                if input_idx is not None and len(fields) > input_idx
                else None
            )
            standardized = (
                fields[standardized_idx]
                if standardized_idx is not None and len(fields) > standardized_idx
                else None
            )
            lm_id = (
                fields[lm_id_idx]
                if lm_id_idx is not None and len(fields) > lm_id_idx
                else None
            )
            formula = (
                fields[formula_idx]
                if formula_idx is not None and len(fields) > formula_idx
                else None
            )
            exact_mass = (
                fields[exact_mass_idx]
                if exact_mass_idx is not None and len(fields) > exact_mass_idx
                else None
            )
            super_class = (
                fields[super_class_idx]
                if super_class_idx is not None and len(fields) > super_class_idx
                else None
            )
            main_class = (
                fields[main_class_idx]
                if main_class_idx is not None and len(fields) > main_class_idx
                else None
            )
            sub_class = (
                fields[sub_class_idx]
                if sub_class_idx is not None and len(fields) > sub_class_idx
                else None
            )
            chebi_id = (
                fields[chebi_id_idx]
                if chebi_id_idx is not None and len(fields) > chebi_id_idx
                else None
            )
            kegg_id = (
                fields[kegg_id_idx]
                if kegg_id_idx is not None and len(fields) > kegg_id_idx
                else None
            )
            refmet_id = (
                fields[refmet_id_idx]
                if refmet_id_idx is not None and len(fields) > refmet_id_idx
                else None
            )

            # Convert dash values to None
            input_name = None if input_name == "-" else input_name
            standardized = None if standardized == "-" else standardized
            lm_id = None if lm_id == "-" else lm_id
            sub_class = None if sub_class == "-" else sub_class
            formula = None if formula == "-" else formula
            exact_mass = None if exact_mass == "-" else exact_mass
            super_class = None if super_class == "-" else super_class
            main_class = None if main_class == "-" else main_class
            chebi_id = None if chebi_id == "-" else chebi_id
            kegg_id = None if kegg_id == "-" else kegg_id
            refmet_id = None if refmet_id == "-" else refmet_id

            result = RefMetResult(
                input_name=input_name,
                standardized_name=standardized,
                lm_id=(lm_id if lm_id else None),
                sub_class=(sub_class if sub_class else None),
                formula=(formula if formula else None),
                exact_mass=(exact_mass if exact_mass else None),
                super_class=(super_class if super_class else None),
                main_class=(main_class if main_class else None),
                chebi_id=(chebi_id if chebi_id else None),
                kegg_id=(kegg_id if kegg_id else None),
                refmet_id=(refmet_id if refmet_id else None),
            )

            # logger.info(f"RefMet result: {result.standardized_name}")
            if input_name:
                lookup[input_name] = result

        # Ensure we have a result for each input name (fallback to identity if no match)
        for name in metabolite_names:
            if name in lookup:
                refmet_results.append(lookup[name])
            else:
                refmet_results.append(RefMetResult(input_name=name))
            # logger.info(
            #     f"Validated '{name}' -> standardized: '{refmet_results[-1].standardized_name}', lm_id: {refmet_results[-1].lm_id}"
            # )

        logger.info(f"Annotated {len(refmet_results)} metabolites via RefMet")
        return refmet_results

    @staticmethod
    def validate_metabolite_names(metabolite_names: List[str]) -> Union[List[RefMetResult], Dict[str, Any]]:
        """Validate metabolite names using RefMet API and return RefMetResult objects.

        Args:
            metabolite_names: List of metabolite name strings to validate

        Returns:
            List of RefMetResult objects, one per input name
        """
        if not metabolite_names:
            return []

        timeout_seconds = RefMet._get_timeout_seconds()
        batch_size = RefMet._get_batch_size()

        if len(metabolite_names) <= batch_size:
            return RefMet._validate_metabolite_names_batch(
                metabolite_names,
                timeout_seconds,
            )

        logger.info(
            "RefMet processing %s metabolites in batches of %s (timeout=%.1fs)",
            len(metabolite_names),
            batch_size,
            timeout_seconds,
        )
        all_results: List[RefMetResult] = []
        for start in range(0, len(metabolite_names), batch_size):
            batch = metabolite_names[start : start + batch_size]
            batch_results = RefMet._validate_metabolite_names_batch(
                batch,
                timeout_seconds,
            )
            if isinstance(batch_results, dict):
                logger.error(
                    "RefMet batch failed at items %s-%s",
                    start,
                    start + len(batch) - 1,
                )
                return batch_results
            all_results.extend(batch_results)

        logger.info(
            "Annotated %s metabolites via RefMet across %s batches",
            len(all_results),
            (len(metabolite_names) + batch_size - 1) // batch_size,
        )
        return all_results

    @staticmethod
    def attach_results_to_samples(
        samples: List[Any], results: List[RefMetResult]
    ) -> None:
        """Attach RefMetResult objects to sample objects as refmet_result attribute.

        Args:
            samples: List of sample objects with sample_name attribute
            results: List of RefMetResult objects (must match length of samples)
        """
        if len(samples) != len(results):
            raise ValueError(
                f"Length mismatch: {len(samples)} samples vs {len(results)} results"
            )

        for sample, result in zip(samples, results):
            sample.refmet_result = result.model_dump()
            logger.debug(
                f"Attached RefMet result to sample {getattr(sample, 'sample_name', 'unknown')}"
            )

    @staticmethod
    def annotate_samples(samples: List[Any]) -> List[RefMetResult]:
        """Convenience method: validate metabolite names and attach results to samples.

        This is a convenience wrapper that calls validate_metabolite_names and
        attach_results_to_samples. For more control, use those methods separately.

        Args:
            samples: List of sample objects with sample_name attribute

        Returns:
            List of RefMetResult objects
        """
        names = [s.sample_name for s in samples]
        results = RefMet.validate_metabolite_names(names)
        RefMet.attach_results_to_samples(samples, results)
        return results

    @staticmethod
    def get_lm_ids(samples: List[Any]) -> List[str]:
        """Return unique LM_IDs from samples that have a refmet_result with lm_id starting with 'LM'."""
        lm_ids = []
        for s in samples:
            r = getattr(s, "refmet_result", None)
            lm_id = None
            if isinstance(r, RefMetResult):
                lm_id = r.lm_id
            elif isinstance(r, dict):
                lm_id = r.get("lm_id")
            if lm_id and lm_id.startswith("LM"):
                lm_ids.append(lm_id)
        return list(set(lm_ids))

    @staticmethod
    def get_unmatched_results(samples: List[Any]) -> List[str]:
        """Return unique standardized names for samples that were not matched (lm_id is None)."""
        unmatched = []
        for s in samples:
            r = getattr(s, "refmet_result", None)
            standardized = None
            lm_id = None
            if isinstance(r, RefMetResult):
                standardized = r.standardized_name
                lm_id = r.lm_id
            elif isinstance(r, dict):
                standardized = r.get("standardized_name")
                lm_id = r.get("lm_id")
            if standardized and lm_id is None:
                unmatched.append(standardized)
        # logger.info("Unmatched samples: %s", unmatched)
        return list(set(unmatched))
