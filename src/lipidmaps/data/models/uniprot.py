"""Helpers for retrieving reaction-linked gene symbols from UniProt."""

from __future__ import annotations

import csv
import io
import logging
from typing import Dict, List

from pydantic import Field

from .base import LipidmapsBaseModel
from ...config import UNIPROT_CONNECT_TIMEOUT, UNIPROT_MAX_RETRIES, UNIPROT_READ_TIMEOUT
from ...http_utils import get_with_retry

logger = logging.getLogger(__name__)


class UniProtGeneRecord(LipidmapsBaseModel):
    """Minimal UniProt record used for reaction gene lookup."""

    accession: str = Field(default="")
    gene_primary: str = Field(default="")
    organism_id: str = Field(default="")
    organism_name: str = Field(default="")
    ec: str = Field(default="")


class UniProtRheaClient(LipidmapsBaseModel):
    """Fetch reviewed UniProt entries associated with a Rhea reaction."""

    base_url: str = Field(default="https://rest.uniprot.org/uniprotkb/search")
    # Short limits (see config): genes are labels only, so a slow UniProt must not
    # hold up a pathway run. Override with LIPIDMAPS_UNIPROT_* environment variables.
    connect_timeout: float = Field(default_factory=lambda: UNIPROT_CONNECT_TIMEOUT, gt=0, le=300)
    read_timeout: float = Field(default_factory=lambda: UNIPROT_READ_TIMEOUT, gt=0, le=300)
    # Retries on 429/5xx responses. 0 = fail at once instead of backing off.
    max_retries: int = Field(default_factory=lambda: UNIPROT_MAX_RETRIES, ge=0, le=10)

    def fetch_gene_records(self, rhea_id: str) -> List[UniProtGeneRecord]:
        """Return reviewed UniProt records for a Rhea identifier."""

        response = get_with_retry(
            self.base_url,
            params={
                "query": f"rhea:{rhea_id} AND reviewed:true",
                "fields": "gene_primary,organism_id,organism_name,ec,accession",
                "format": "tsv",
            },
            timeout=(self.connect_timeout, self.read_timeout),
            max_retries=self.max_retries,
        )
        response.raise_for_status()
        return self._parse_tsv(response.text)

    @staticmethod
    def _parse_tsv(payload: str) -> List[UniProtGeneRecord]:
        """Parse UniProt TSV search results."""

        if not payload.strip():
            return []

        reader = csv.DictReader(io.StringIO(payload), delimiter="\t")
        if not reader.fieldnames:
            return []

        header_map: Dict[str, str] = {}
        for header in reader.fieldnames:
            normalized = header.strip().lower()
            if normalized == "entry":
                header_map["accession"] = header
            elif "gene" in normalized and "primary" in normalized:
                header_map["gene_primary"] = header
            elif "organism" in normalized and "id" in normalized:
                header_map["organism_id"] = header
            elif "organism" in normalized:
                header_map["organism_name"] = header
            elif normalized.startswith("ec"):
                header_map["ec"] = header

        records: List[UniProtGeneRecord] = []
        for row in reader:
            records.append(
                UniProtGeneRecord(
                    accession=(row.get(header_map.get("accession", ""), "") or "").strip(),
                    gene_primary=(row.get(header_map.get("gene_primary", ""), "") or "").strip(),
                    organism_id=(row.get(header_map.get("organism_id", ""), "") or "").strip(),
                    organism_name=(row.get(header_map.get("organism_name", ""), "") or "").strip(),
                    ec=(row.get(header_map.get("ec", ""), "") or "").strip(),
                )
            )

        logger.debug("Parsed %s UniProt records", len(records))
        return records
