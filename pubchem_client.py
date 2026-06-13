#!/usr/bin/env python3
"""
PubChem API Client — shared module for PDE calculator scripts.

Zero dependencies beyond Python stdlib. Shared by pde_auto.py and pde_calc.py.

Usage:
    from pubchem_client import get_cid, get_compound_name, get_toxicity_text
    cid = get_cid("methanol")
    name = get_compound_name(cid)
    text = get_toxicity_text(cid)
"""

import json
import sys
import urllib.parse
import urllib.request
import urllib.error

USER_AGENT = "PDE-Calculator/1.2 (Claude Code skill)"


def _api_request(url: str, timeout: int = 25) -> dict:
    """Make a PubChem REST API request with error handling."""
    req = urllib.request.Request(url, headers={
        "User-Agent": USER_AGENT,
        "Accept": "application/json",
    })
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read())
    except urllib.error.HTTPError as e:
        if e.code == 404:
            print(f"[ERROR] Compound not found (404)", file=sys.stderr)
        elif e.code == 502:
            print(f"[ERROR] PubChem gateway error (502) — retry later", file=sys.stderr)
        else:
            print(f"[ERROR] HTTP {e.code}: {e.reason}", file=sys.stderr)
        sys.exit(1)
    except urllib.error.URLError as e:
        print(f"[ERROR] Network: {e.reason}", file=sys.stderr)
        print("[HINT] Check internet connection or try browser fallback", file=sys.stderr)
        sys.exit(1)


def get_cid(name_or_cas: str) -> int:
    """Resolve substance name or CAS number to PubChem Compound ID (CID).

    Args:
        name_or_cas: Chemical name (e.g. "methanol") or CAS number (e.g. "67-56-1").

    Returns:
        PubChem CID as integer.

    Raises:
        SystemExit(1) if the compound cannot be resolved.
    """
    encoded = urllib.parse.quote(name_or_cas)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{encoded}/cids/JSON"
    data = _api_request(url, timeout=15)
    try:
        return int(data["IdentifierList"]["CID"][0])
    except (KeyError, IndexError, TypeError):
        print(f"[ERROR] Cannot resolve '{name_or_cas}' to a PubChem CID", file=sys.stderr)
        sys.exit(1)


def get_compound_name(cid: int) -> str:
    """Get the preferred compound name for a given PubChem CID.

    Args:
        cid: PubChem Compound ID.

    Returns:
        Compound name string, or "CID {cid}" on failure.
    """
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/description/JSON"
    try:
        data = _api_request(url, timeout=10)
        return data["InformationList"]["Information"][1]["Title"]
    except Exception:
        return f"CID {cid}"


def get_toxicity_text(cid: int) -> str:
    """Fetch the Toxicity Summary section from PubChem PUG View API.

    Extracts all text paragraphs (>30 chars) from the "Toxicity Summary"
    section of the PubChem compound record. This is free-text data from
    the HSDB (Hazardous Substances Data Bank).

    Args:
        cid: PubChem Compound ID.

    Returns:
        Concatenated toxicity summary text, or empty string if none found.
    """
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON/"
        f"?heading=Toxicity+Summary"
    )
    data = _api_request(url, timeout=25)
    rec = data.get("Record", {})
    texts: list[str] = []

    def _extract(section: dict, depth: int = 0) -> None:
        if depth > 10:
            return
        if "Information" in section:
            for info in section["Information"]:
                if "Value" in info and "StringWithMarkup" in info["Value"]:
                    full = "".join(
                        swm.get("String", "") for swm in info["Value"]["StringWithMarkup"]
                    )
                    if len(full) > 30:
                        texts.append(full)
        for sub in section.get("Section", []):
            _extract(sub, depth + 1)

    for section in rec.get("Section", []):
        _extract(section)

    return "\n".join(texts)
