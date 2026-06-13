#!/usr/bin/env python3
"""
PubChem PDE Calculator -- Command-line PDE Calculation

Usage:
  python pde_calc.py "benzyl alcohol" 100 5 10 5 1 1
  python pde_calc.py "benzyl alcohol" 100 5 10 5 1 1 10    # with sensitivity F4=10
  python pde_calc.py "benzyl alcohol" 100 5 10 5 1 1 10 60  # custom body weight
  python pde_calc.py --auto "benzyl alcohol"                # PubChem API lookup
  python pde_calc.py --help

Arguments (manual mode):
  1. substance name/CAS
  2. NOAEL (mg/kg/day)
  3. F1 (species factor)
  4. F2 (individual variability)
  5. F3 (duration factor)
  6. F4 (severity factor)
  7. F5 (NOAEL/LOAEL factor)
  8. sensitivity F4 override (optional)
  9. body weight kg (optional, default 50)

Flags:
  --auto    Query PubChem API and print toxicity summary text
  --help    Show this help

Dependencies: Python 3.7+ (stdlib only -- no pip packages needed)
"""

import json
import sys
import urllib.parse
import urllib.request
import urllib.error
from typing import Optional

# Shared PubChem client
from pubchem_client import get_cid, get_compound_name, get_toxicity_text

__version__ = "1.2.0"


def extract_doses(text: str) -> list[str]:
    """Extract raw dose values (mg/kg) from text for manual inspection."""
    return list(set(re.findall(r'(\d+)\s*mg/kg', text)))  # noqa: F821


def calculate_pde(
    noael: float,
    f1: float,
    f2: float,
    f3: float,
    f4: float,
    f5: float,
    bw: float = 50.0,
) -> float:
    """Calculate PDE (mg/day) from NOAEL and ICH Q3C F-factors."""
    return (float(noael) * bw) / (f1 * f2 * f3 * f4 * f5)


def generate_report(
    substance: str,
    cid: str,
    noael: float,
    loael: Optional[float],
    f1: float, f2: float, f3: float, f4: float, f5: float,
    bw: float,
    pde: float,
    sensitivity: Optional[float],
    notes: dict,
) -> str:
    """Generate a formatted PDE report string."""
    sep = "=" * 55
    lines = [
        sep,
        "PERMITTED DAILY EXPOSURE (PDE) REPORT",
        sep,
        "",
        f"Substance:     {substance} (CID {cid})",
        f"Source study:  {notes.get('study', 'N/A')}",
        f"Dose range:    {notes.get('dose_range', 'N/A')}",
        f"NOAEL:         {noael} mg/kg/day",
        f"LOAEL:         {loael or 'N/A'}",
        "",
        "--- ICH Q3C Factors ---",
        f"F1 (species):          {f1}   {notes.get('f1_reason', '')}",
        f"F2 (inter-individual): {f2}   {notes.get('f2_reason', '')}",
        f"F3 (duration):         {f3}   {notes.get('f3_reason', '')}",
        f"F4 (severity):         {f4}   {notes.get('f4_reason', '')}",
        f"F5 (NOAEL/LOAEL):     {f5}   {notes.get('f5_reason', '')}",
        f"Body weight:           {bw} kg (ICH standard)",
        "",
        "--- Calculation ---",
        f"PDE = ({noael} x {bw}) / ({f1} x {f2} x {f3} x {f4} x {f5})",
        f"PDE = {noael * bw} / {f1 * f2 * f3 * f4 * f5}",
        f"PDE = {pde:.2f} mg/day",
        f"PDE = {pde * 1000:.1f} ug/day",
        "",
    ]
    if pde > 0:
        vol_ml = 100
        lines.append(f"Concentration @ {vol_ml}mL: {pde / vol_ml * 1000:.2f} ug/mL")
    if sensitivity is not None:
        pde_alt = calculate_pde(noael, f1, f2, f3, sensitivity, f5, bw)
        lines.extend([
            "",
            "--- Sensitivity Analysis ---",
            f"Alternative F4 = {sensitivity}:",
            f"  PDE = {noael * bw} / ({f1}x{f2}x{f3}x{sensitivity}x{f5})",
            f"  PDE = {pde_alt:.2f} mg/day",
        ])
    lines.append(f"\n{sep}")
    return "\n".join(lines)


def main() -> None:
    if "--help" in sys.argv or len(sys.argv) < 2:
        print(__doc__)
        return

    # --auto mode
    if "--auto" in sys.argv:
        name = sys.argv[2] if len(sys.argv) > 2 else None
        if not name:
            print("Error: --auto requires a substance name")
            return
        try:
            cid = get_cid(name)
            text = get_toxicity_text(cid)
        except Exception:
            print("[ERROR] Failed to fetch PubChem data")
            sys.exit(1)
        print(f"\nPubChem CID: {cid}\n")
        print("--- Toxicity Summary ---")
        print(text[:2000] + ("\n...[truncated]" if len(text) > 2000 else ""))
        print("\n--- Extract NOAEL manually and re-run with F factors ---")
        return

    # Manual mode: parse positional args
    name = sys.argv[1]
    noael = float(sys.argv[2])
    f1 = float(sys.argv[3])
    f2 = float(sys.argv[4])
    f3 = float(sys.argv[5])
    f4 = float(sys.argv[6])
    f5 = float(sys.argv[7])
    sensitivity = float(sys.argv[8]) if len(sys.argv) > 8 else None
    bw = float(sys.argv[9]) if len(sys.argv) > 9 else 50.0

    try:
        cid = str(get_cid(name))
    except Exception:
        cid = "N/A"

    pde = calculate_pde(noael, f1, f2, f3, f4, f5, bw)
    report = generate_report(
        substance=name,
        cid=cid,
        noael=noael,
        loael=None,
        f1=f1, f2=f2, f3=f3, f4=f4, f5=f5,
        bw=bw,
        pde=pde,
        sensitivity=sensitivity,
        notes={},
    )
    print(report)


if __name__ == "__main__":
    main()
