from __future__ import annotations

import os
from pathlib import Path


def _load_env_file() -> None:
	"""Load KEY=VALUE pairs from a local ``.env`` file into ``os.environ``.

	Looks at ``$LIPIDMAPS_ENV_FILE`` if set, otherwise ``.env`` in the current
	working directory. Existing environment variables always win, so a real
	environment (e.g. the BioPAN server) is never overridden. ``.env`` is
	git-ignored; never commit tokens.
	"""
	path = Path(os.getenv("LIPIDMAPS_ENV_FILE", ".env"))
	try:
		lines = path.read_text(encoding="utf-8").splitlines()
	except OSError:
		return
	for line in lines:
		line = line.strip()
		if not line or line.startswith("#") or "=" not in line:
			continue
		key, _, value = line.removeprefix("export ").partition("=")
		key = key.strip()
		value = value.strip().strip('"').strip("'")
		if key and key not in os.environ:
			os.environ[key] = value


_load_env_file()

# Base URL for the ReactionChecker / LMSD reactions service.
# Can be overridden with the environment variable `LMSD_REACTIONS_BASE_URL`.
LMSD_REACTIONS_BASE_URL = os.getenv(
	"LMSD_REACTIONS_BASE_URL", "https://dev.lipidmaps.org"
)

# Live UniProt gene lookups (BioPAN fallback when the reactions API has no
# genes). Genes are display labels only, so keep these short: a slow or
# unreachable UniProt must never hold up an analysis.
def _env_float(name: str, default: float) -> float:
	try:
		return float(os.getenv(name, default))
	except (TypeError, ValueError):
		return default


UNIPROT_CONNECT_TIMEOUT = _env_float("LIPIDMAPS_UNIPROT_CONNECT_TIMEOUT", 5.0)
UNIPROT_READ_TIMEOUT = _env_float("LIPIDMAPS_UNIPROT_READ_TIMEOUT", 10.0)
UNIPROT_MAX_RETRIES = int(_env_float("LIPIDMAPS_UNIPROT_MAX_RETRIES", 0))

# User-Agent sent on all outbound HTTP requests. Identifies this package to
# remote services; some hosts block the default `python-requests` UA via bot
# protection, so we always send an explicit identifier.
USER_AGENT = "lipidmaps_py"
DEFAULT_HEADERS = {"User-Agent": USER_AGENT}

# Download token from your LIPID MAPS profile (20 letters), required by
# protected endpoints (e.g. RefMet). Set it in the environment or in a git-ignored `.env`.
# Read at request time so it can be set after import.
DOWNLOAD_TOKEN_ENV_VAR = "LIPIDMAPS_DOWNLOAD_TOKEN"


def get_download_token() -> str | None:
	return (os.getenv(DOWNLOAD_TOKEN_ENV_VAR) or "").strip() or None
