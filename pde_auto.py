#!/usr/bin/env python3
"""
PDE Auto-Calculator -- Automated PubChem-based PDE Workflow

Usage:
  python pde_auto.py "benzyl alcohol"              # interactive auto mode (default)
  python pde_auto.py "methanol" --batch             # non-interactive, auto-accept detected values
  python pde_auto.py "methanol" --batch --json      # non-interactive, JSON output
  python pde_auto.py 100-51-6                       # CAS number lookup
  python pde_auto.py --manual "benzyl alcohol"      # interactive manual NOAEL input
  python pde_auto.py "benzyl alcohol" 100 5 10 5 1 1  # legacy: all params on command line

Modes:
  auto (default)  Query PubChem, parse study data, guide interactive factor assignment.
  --batch          Non-interactive: accept auto-detected NOAEL/F-factors, no prompts.
  --json           With --batch: output structured JSON instead of human-readable report.
  --manual         Skip PubChem parsing, enter NOAEL and F-factors interactively.

Dependencies: Python 3.7+ (stdlib only -- no pip packages needed)
"""

from __future__ import annotations

import json
import re
import sys
import time
from dataclasses import dataclass, field, asdict
from typing import Optional

# Shared PubChem client
from pubchem_client import get_cid, get_compound_name, get_toxicity_text

__version__ = "1.2.0"

# ─── Data Classes ────────────────────────────────────────────────────


@dataclass
class StudyData:
    """Parsed toxicity study parameters from PubChem text."""
    cid: int = 0
    compound_name: str = ""
    species: Optional[str] = None
    duration_days: Optional[int] = None
    doses: list[float] = field(default_factory=list)
    noael_guess: Optional[float] = None
    loael_guess: Optional[float] = None
    clues: list[str] = field(default_factory=list)
    raw_text: str = ""


@dataclass
class PdeInputs:
    """Final PDE calculation inputs (after factor assignment)."""
    noael: float
    f1: int
    f2: int
    f3: int
    f4: int
    f5: int
    body_weight: int = 50
    sensitivity_f4: Optional[int] = None

    f1_reason: str = ""
    f2_reason: str = ""
    f3_reason: str = ""
    f4_reason: str = ""
    f5_reason: str = ""


@dataclass
class PdeResult:
    """PDE calculation result."""
    substance: str
    cid: int
    noael: float
    loael: Optional[float]
    f1: int
    f2: int
    f3: int
    f4: int
    f5: int
    body_weight: int
    pde_mg: float
    pde_ug: float
    sensitivity_mg: Optional[float] = None
    species: Optional[str] = None
    duration_days: Optional[int] = None
    doses: list[float] = field(default_factory=list)
    f1_reason: str = ""
    f2_reason: str = ""
    f3_reason: str = ""
    f4_reason: str = ""
    f5_reason: str = ""
    toxicity_snippets: list[str] = field(default_factory=list)
    version: str = __version__
    generated_at: str = ""

    def to_json(self) -> str:
        d = asdict(self)
        d["pde_mg"] = round(self.pde_mg, 4)
        d["pde_ug"] = round(self.pde_ug, 1)
        if self.sensitivity_mg is not None:
            d["sensitivity_mg"] = round(self.sensitivity_mg, 4)
        return json.dumps(d, ensure_ascii=False, indent=2)


# ─── Text Parsing Layer ──────────────────────────────────────────────

# Species keyword map (longest-match-first via sorted in detect_species)
SPECIES_MAP = {
    "guinea pig": "guinea pig", "guinea pigs": "guinea pig",
    "rat": "rat", "rats": "rat", "murine": "rat",
    "mouse": "mouse", "mice": "mouse",
    "dog": "dog", "dogs": "dog", "beagle": "dog",
    "rabbit": "rabbit", "rabbits": "rabbit",
    "monkey": "monkey", "monkeys": "monkey", "primate": "monkey",
    "cat": "cat", "cats": "cat", "feline": "cat",
    "hamster": "hamster", "hamsters": "hamster",
}

F1_MAP = {
    "rat": 5, "mouse": 12, "dog": 2, "rabbit": 2.5,
    "monkey": 3, "cat": 2.5, "hamster": 10, "guinea pig": 5,
    "human": 1, "pig": 1.5, "chicken": 5,
}


def detect_species(text: str) -> Optional[str]:
    """Detect the first test species mentioned in toxicity text.

    Uses longest-keyword-first matching to avoid "rat" matching inside "guinea pig".
    Returns the canonical species name, or None.
    """
    text_lower = text.lower()
    for keyword in sorted(SPECIES_MAP, key=len, reverse=True):
        if re.search(r'\b' + re.escape(keyword) + r'\b', text_lower):
            return SPECIES_MAP[keyword]
    return None


def detect_duration(text: str) -> Optional[int]:
    """Detect study duration in days from toxicity text.

    Recognizes patterns like "13 weeks", "90-day", "2 years", "14 d".
    Returns days as integer, or None if no duration found.
    """
    patterns = [
        (r'(\d+)\s*-?\s*y(?:ea)?rs?\b', lambda m: int(m.group(1)) * 365),
        (r'(\d+)\s*-?\s*months?\b', lambda m: int(m.group(1)) * 30),
        (r'(\d+)\s*-?\s*weeks?\b', lambda m: int(m.group(1)) * 7),
        (r'(\d+)\s*-?\s*d(?:ays?)?\b', lambda m: int(m.group(1))),
    ]
    text_lower = text.lower()
    for pattern, converter in patterns:
        m = re.search(pattern, text_lower)
        if m:
            return converter(m)
    return None


def extract_dose_numbers(text: str) -> list[float]:
    """Extract all dose values (mg/kg) from toxicity text.

    Handles:
      - "50, 100, 200, 400, and 800 mg/kg"
      - "750 mg/kg/day"
      - "2.5 g/kg bw/day" (converted to mg/kg)
      - "10% in feed" (rough estimate: % × 10 = mg/kg)
    """
    doses: set[float] = set()
    # g/kg → mg/kg conversion
    for m in re.finditer(r'(\d+(?:\.\d+)?)\s*g/kg', text):
        doses.add(float(m.group(1)) * 1000)
    # mg/kg
    for m in re.finditer(r'(\d+(?:\.\d+)?)\s*mg/kg', text):
        doses.add(float(m.group(1)))
    # percentage in feed/water (rough conversion)
    for m in re.finditer(
        r'(\d+(?:\.\d+)?)\s*%\s*in\s+(?:feed|diet|water|drinking water)',
        text.lower()
    ):
        doses.add(float(m.group(1)) * 10)
    return sorted(doses)


def guess_noael_from_study(
    text: str, doses: list[float]
) -> tuple[Optional[float], list[str]]:
    """Heuristically determine NOAEL from study description text.

    Decision logic (in priority order):
      1. Explicit "no adverse effect at X mg/kg" → NOAEL = X
      2. "Effect at Y mg/kg" + previous lower dose X → NOAEL = X, LOAEL = Y
      3. "Effect at lowest dose tested Z" → NOAEL unknown, LOAEL = Z
      4. "No adverse effects" anywhere + doses present → NOAEL = max dose

    Returns (NOAEL or None, list of diagnostic clue strings).
    """
    if not doses:
        return None, []

    text_lower = text.lower()
    clues: list[str] = []

    # Priority 1: explicit "no adverse effect at X"
    for d in reversed(doses):
        int_d = int(d)
        patterns = [
            rf'no\s+(?:adverse\s+)?effect[s]?\b.*?\b{int_d}\b',
            rf'{int_d}\b.*?no\s+(?:adverse\s+)?effect',
            rf'did\s+not\s+result\s+in\s+adverse\s+effects.*?\b{int_d}\b',
            rf'not\s+toxic\s+at\s+{int_d}',
            rf'no\s+(?:adverse\s+)?effects\s+(?:were\s+)?(?:observed\s+)?(?:at|up\s+to)\s+{int_d}',
        ]
        for pat in patterns:
            if re.search(pat, text_lower):
                clues.append(f"Explicit 'no effect' at {int_d} mg/kg/day")
                return d, [
                    f"NOAEL={int_d} mg/kg/day (explicit no-effect at top dose)"
                ]

    # Priority 2: detect LOAEL → infer NOAEL as previous dose
    for d in doses:
        int_d = int(d)
        pats = [
            rf'(?:reduction|increase|change|effect|sign|toxicity).*?at.*?{int_d}\s*mg/kg',
            rf'{int_d}\s*mg/kg.*?(?:reduction|increase|change|effect|toxicity)',
            rf'(?:greater|higher|equal)\s+than\s+{int_d}',
            rf'at\s+{int_d}\s*mg/kg',
        ]
        for pat in pats:
            if re.search(pat, text_lower):
                dose_idx = doses.index(d)
                if dose_idx > 0:
                    noael = doses[dose_idx - 1]
                    clues.append(
                        f"Effect at {int_d} mg/kg/day (LOAEL), "
                        f"no effect at previous dose {int(noael)} mg/kg/day"
                    )
                    return noael, [
                        f"NOAEL={int(noael)} mg/kg/day (from {int(d)} LOAEL detection)",
                        f"LOAEL={int(d)} mg/kg/day",
                    ]
                else:
                    clues.append(f"Effect even at lowest dose {int_d} mg/kg/day")
                    return None, [
                        f"LOAEL={int_d} mg/kg/day "
                        f"(lowest dose tested shows effect -- NOAEL unknown)"
                    ]

    # Priority 3: "no adverse effects" anywhere → max dose = NOAEL
    if re.search(r'no\s+(?:adverse\s+)?effects?\b', text_lower):
        hd = int(doses[-1])
        clues.append("No adverse effects reported at any dose")
        return doses[-1], [f"NOAEL={hd} mg/kg/day (no effects at max dose)"]

    return None, clues


def assign_f1(species: Optional[str]) -> tuple[int, str]:
    """Assign F1 (species extrapolation factor)."""
    if species is None:
        return 5, "unknown species -- default rat=5"
    f1 = F1_MAP.get(species, 5)
    return f1, f"{species} -> human (F1={f1})"


def assign_f3(duration_days: Optional[int]) -> tuple[int, str]:
    """Assign F3 (study duration factor)."""
    if duration_days is None:
        return 5, "unknown duration -- default 5"
    if duration_days < 14:
        return 10, f"{duration_days}d (< 2 weeks)"
    elif duration_days < 183:
        return 5, f"{duration_days}d (2 weeks ~ 6 months)"
    elif duration_days < 365:
        return 2, f"{duration_days}d (6 months ~ 1 year)"
    else:
        return 1, f"{duration_days}d (>= 1 year)"


# ─── UI Helpers ──────────────────────────────────────────────────────

def print_header(text: str) -> None:
    print(f"\n{'─' * 55}")
    print(text)
    print(f"{'─' * 55}")


def print_data(key: str, value: str) -> None:
    print(f"  {key:25s} {value}")


# ─── Data Collection ─────────────────────────────────────────────────

def collect_data(name: str) -> StudyData:
    """Steps 1-3: resolve CID, fetch toxicity data, parse study parameters."""
    # Step 1: CID lookup
    print("  [1/4] Resolving PubChem CID...", end=" ")
    sys.stdout.flush()
    cid = get_cid(name)
    compound_name = get_compound_name(cid)
    print(f"CID={cid} ({compound_name})")

    # Step 2: toxicity data
    print("  [2/4] Fetching toxicity summary...", end=" ")
    sys.stdout.flush()
    text = get_toxicity_text(cid)
    if not text or len(text) < 50:
        print("EMPTY")
        print("\n[WARN] No toxicity data found via PubChem API for this substance.")
        print(f"[HINT] Open https://pubchem.ncbi.nlm.nih.gov/compound/{cid}#section=Toxicity")
        print("       in a browser to review data manually.")
        sys.exit(1)

    preview = text[:200].replace('\n', ' ').strip()
    print(f"OK ({len(text)} chars)")
    print(f"       Preview: {preview}...")

    # Step 3: parse
    print("  [3/4] Parsing study parameters...")
    species = detect_species(text)
    duration_days = detect_duration(text)
    doses = extract_dose_numbers(text)
    noael_guess, clues = guess_noael_from_study(text, doses)

    print_data("Detected species", species or "not found")
    print_data("Duration (days)",
               str(duration_days) if duration_days else "not found")
    dose_str = ", ".join(str(int(d)) for d in doses[:10])
    print_data("Doses found", dose_str if doses else "none")
    if len(doses) > 10:
        print_data("", f"(+ {len(doses) - 10} more)")
    for c in clues:
        print_data(">>", c)
    print()

    # Extract LOAEL from clues
    loael_guess = None
    for c in clues:
        m = re.search(r'LOAEL=(\d+)', c)
        if m:
            loael_guess = float(m.group(1))

    return StudyData(
        cid=cid,
        compound_name=compound_name,
        species=species,
        duration_days=duration_days,
        doses=doses,
        noael_guess=noael_guess,
        loael_guess=loael_guess,
        clues=clues,
        raw_text=text,
    )


# ─── Factor Assignment ───────────────────────────────────────────────

def assign_factors_interactive(study: StudyData) -> PdeInputs:
    """Step 4: interactive factor assignment (prompts user)."""
    print("  [4/4] Factor assignment...\n")
    loael = study.loael_guess  # initialized from collect_data; never undefined

    # --- NOAEL ---
    if study.noael_guess is not None:
        print(f"  >> Suggested NOAEL: {int(study.noael_guess)} mg/kg/day")
        print(f"  >> Suggested LOAEL: {int(loael) if loael else 'N/A'} mg/kg/day")
        raw = input("  >> Accept NOAEL? [Y]/n: ").strip().lower()
        if raw in ('n', 'no'):
            try:
                noael = float(input("  >> Enter NOAEL (mg/kg/day): ").strip())
            except ValueError:
                noael = study.noael_guess
                print(f"     Using detected: {int(study.noael_guess)}")
        else:
            noael = study.noael_guess
    else:
        print("  >> Could not auto-determine NOAEL.")
        try:
            noael = float(input("  >> Enter NOAEL (mg/kg/day): ").strip())
        except ValueError:
            print("[ERROR] Invalid NOAEL value")
            sys.exit(1)
        loael = None

    # --- F1 ---
    f1_val, f1_reason = assign_f1(study.species)
    print(f"\n  F1: {f1_reason}")
    raw = input(f"  >> Accept F1={int(f1_val)}? [Y]/n: ").strip().lower()
    f1 = f1_val if raw not in ('n', 'no') else _input_float("  >> Enter F1: ", f1_val)

    # --- F2 ---
    print("\n  F2 (inter-individual): standard = 10")
    raw = input("  >> Accept F2=10? [Y]/n: ").strip().lower()
    f2 = 5 if raw in ('n', 'no') else 10
    f2_reason = "standard" if f2 == 10 else "reduced (justification required)"

    # --- F3 ---
    f3_val, f3_reason = assign_f3(study.duration_days)
    print(f"\n  F3: {f3_reason}")
    raw = input(f"  >> Accept F3={int(f3_val)}? [Y]/n: ").strip().lower()
    f3 = f3_val if raw not in ('n', 'no') else _input_float("  >> Enter F3: ", f3_val)

    # --- F4 ---
    has_severe = input(
        "\n  Is the critical effect at NOAEL severe? (neuro/carc/repro) [y/N]: "
    ).strip().lower()
    if has_severe in ('y', 'yes'):
        f4 = 10
        f4_reason = "severe toxicity at critical endpoint"
    else:
        f4 = 1
        f4_reason = "non-severe at critical endpoint"
    print(f"  F4 = {int(f4)} ({f4_reason})")

    # --- F5 ---
    f5 = 1 if study.noael_guess is not None else 10
    f5_reason = "NOAEL available" if f5 == 1 else "LOAEL only"
    print(f"  F5 = {f5} ({f5_reason})")

    # --- Sensitivity ---
    sensitivity = None
    if f4 == 1:
        raw = input("\n  Run sensitivity with F4=10? [y/N]: ").strip().lower()
        if raw in ('y', 'yes'):
            sensitivity = 10

    print(f"\n  Body weight: 50 kg (ICH standard)")

    return PdeInputs(
        noael=float(noael),
        f1=int(f1),
        f2=int(f2),
        f3=int(f3),
        f4=int(f4),
        f5=int(f5),
        body_weight=50,
        sensitivity_f4=sensitivity,
        f1_reason=f1_reason,
        f2_reason=f2_reason,
        f3_reason=f3_reason,
        f4_reason=f4_reason,
        f5_reason=f5_reason,
    )


def assign_factors_batch(study: StudyData) -> PdeInputs:
    """Non-interactive factor assignment: accept all auto-detected values."""
    # Use NOAEL guess or fail
    if study.noael_guess is None:
        print("[ERROR] Cannot auto-determine NOAEL; --batch requires detectable NOAEL.",
              file=sys.stderr)
        print("[HINT] Try interactive mode: python pde_auto.py \"substance\"",
              file=sys.stderr)
        sys.exit(1)

    noael = float(study.noael_guess)
    loael = study.loael_guess  # may be None
    f1, f1_reason = assign_f1(study.species)
    f2, f2_reason = 10, "standard"
    f3, f3_reason = assign_f3(study.duration_days)
    f4, f4_reason = 1, "non-severe (batch default; verify if neuro/carc/repro)"
    f5, f5_reason = (1, "NOAEL available") if study.noael_guess else (10, "LOAEL only")
    sensitivity = 10  # always run pessimistic sensitivity in batch mode

    return PdeInputs(
        noael=noael,
        f1=int(f1),
        f2=int(f2),
        f3=int(f3),
        f4=int(f4),
        f5=int(f5),
        body_weight=50,
        sensitivity_f4=sensitivity,
        f1_reason=f1_reason,
        f2_reason=f2_reason,
        f3_reason=f3_reason,
        f4_reason=f4_reason,
        f5_reason=f5_reason,
    )


def _input_float(prompt: str, fallback: float) -> float:
    """Read a float from stdin, returning fallback on error."""
    try:
        return float(input(prompt).strip())
    except ValueError:
        return float(fallback)


# ─── Calculation ─────────────────────────────────────────────────────

def calculate_pde(inputs: PdeInputs) -> PdeResult:
    """Run PDE calculation from factored inputs. Returns PdeResult."""
    bw = float(inputs.body_weight)
    total_f = float(inputs.f1 * inputs.f2 * inputs.f3 * inputs.f4 * inputs.f5)
    pde_mg = (inputs.noael * bw) / total_f

    sensitivity_mg = None
    if inputs.sensitivity_f4 is not None:
        sens_f = float(
            inputs.f1 * inputs.f2 * inputs.f3 * inputs.sensitivity_f4 * inputs.f5
        )
        sensitivity_mg = (inputs.noael * bw) / sens_f

    return PdeResult(
        substance="",   # filled by caller
        cid=0,
        noael=inputs.noael,
        loael=None,
        f1=inputs.f1,
        f2=inputs.f2,
        f3=inputs.f3,
        f4=inputs.f4,
        f5=inputs.f5,
        body_weight=inputs.body_weight,
        pde_mg=pde_mg,
        pde_ug=pde_mg * 1000,
        sensitivity_mg=sensitivity_mg,
        f1_reason=inputs.f1_reason,
        f2_reason=inputs.f2_reason,
        f3_reason=inputs.f3_reason,
        f4_reason=inputs.f4_reason,
        f5_reason=inputs.f5_reason,
        generated_at=time.strftime("%Y-%m-%dT%H:%M:%S"),
    )


# ─── Output ──────────────────────────────────────────────────────────

def print_calculation(result: PdeResult) -> None:
    """Print the PDE calculation step."""
    print_header("PDE CALCULATION")
    f_total = result.f1 * result.f2 * result.f3 * result.f4 * result.f5
    numerator = result.noael * result.body_weight
    print(f"\n    PDE = ({int(result.noael)} x {result.body_weight}) / "
          f"({result.f1} x {result.f2} x {result.f3} x {result.f4} x {result.f5})")
    print(f"    PDE = {int(numerator)} / {f_total}")
    print(f"    PDE = {result.pde_mg:.2f} mg/day")
    print(f"    PDE = {result.pde_ug:.1f} ug/day")

    if result.sensitivity_mg is not None:
        print(f"\n    Sensitivity (F4=10):")
        print(f"    PDE = {result.sensitivity_mg:.2f} mg/day")

    print(f"\n    Concentration conversion:")
    for vol in [0.5, 1, 2, 10, 50, 100, 250, 500]:
        conc = result.pde_mg / vol * 1000
        print(f"      @ {vol:>4} mL dose volume: {conc:.2f} ug/mL ({conc:.2f} ppm)")


def print_full_report(result: PdeResult, toxicity_text: str) -> None:
    """Print the complete PDE report."""
    print_header("FULL PDE REPORT")

    lines = [
        "=" * 55,
        "PERMITTED DAILY EXPOSURE (PDE) REPORT",
        "=" * 55,
        "",
        f"Generated:     {result.generated_at}",
        f"Script:        pde_auto.py v{result.version}",
        f"Data source:   PubChem (https://pubchem.ncbi.nlm.nih.gov)",
        "",
        f"Substance:     {result.substance} (CID {result.cid})",
        f"Source study:  Species={result.species or 'unknown'}, "
        f"Duration={result.duration_days or 'unknown'} days",
        f"Dose range:    {', '.join(str(int(d)) for d in result.doses[:10]) if result.doses else 'N/A'} mg/kg/day",
        f"NOAEL:         {int(result.noael) if result.noael else 'N/A'} mg/kg/day",
        f"LOAEL:         {int(result.loael) if result.loael else 'N/A'} mg/kg/day",
        "",
        "--- ICH Q3C Factors ---",
        f"F1 (species):          {result.f1}   ({result.f1_reason})",
        f"F2 (inter-individual): {result.f2}   ({result.f2_reason})",
        f"F3 (duration):         {result.f3}   ({result.f3_reason})",
        f"F4 (severity):         {result.f4}   ({result.f4_reason})",
        f"F5 (NOAEL/LOAEL):     {result.f5}   ({result.f5_reason})",
        f"Body weight:           {result.body_weight} kg (ICH standard)",
        "",
        "--- Calculation ---",
        f"PDE = ({int(result.noael)} x {result.body_weight}) / "
        f"({result.f1} x {result.f2} x {result.f3} x {result.f4} x {result.f5})",
        f"PDE = {int(result.noael * result.body_weight)} / "
        f"{result.f1 * result.f2 * result.f3 * result.f4 * result.f5}",
        f"PDE = {result.pde_mg:.2f} mg/day",
        f"PDE = {result.pde_ug:.1f} ug/day",
        "",
    ]

    if result.sensitivity_mg is not None:
        lines.extend([
            "--- Sensitivity Analysis ---",
            "Alternative F4 = 10 (severe toxicity concern):",
            f"  PDE = {result.sensitivity_mg:.2f} mg/day",
            "",
        ])

    lines.extend([
        "--- Concentration Conversion ---",
    ])
    for vol in [0.5, 1, 2, 10, 50, 100, 250, 500]:
        conc = result.pde_mg / vol * 1000
        if conc >= 1:
            lines.append(f"  @ {vol:>4} mL dose volume: {conc:.2f} ug/mL")
        else:
            lines.append(f"  @ {vol:>4} mL dose volume: {conc * 1000:.4f} ng/mL")

    # Key toxicity snippets
    lines.append("")
    lines.append("--- Key Toxicity Data from PubChem ---")
    snippets = re.findall(
        r'[^.]*?(?:LD50|NOAEL|LOAEL|NOEL|LOEL|mg/kg|g/kg)[^.]*\.',
        toxicity_text, re.IGNORECASE
    )[:6]
    if snippets:
        for s in snippets:
            lines.append(f"  - {s.strip()}.")
    else:
        lines.append("  (no matching toxicity snippets extracted)")

    lines.append(f"\n{'=' * 55}")
    print("\n".join(lines))


# ─── Main Entry Points ───────────────────────────────────────────────

def auto_pde(name: str) -> None:
    """Full interactive PDE workflow."""
    print_header("PDE AUTO-CALCULATOR v" + __version__)
    print_data("Input", name)
    print()

    study = collect_data(name)
    inputs = assign_factors_interactive(study)
    print_calculation(build_result(name, study, inputs))
    print_full_report(build_result(name, study, inputs), study.raw_text)


def batch_pde(name: str, json_output: bool = False) -> None:
    """Non-interactive PDE workflow."""
    study = collect_data(name)
    inputs = assign_factors_batch(study)
    result = build_result(name, study, inputs)

    if json_output:
        print(result.to_json())
    else:
        print_header(f"PDE AUTO-CALCULATOR v{__version__} [BATCH]")
        print_data("Input", name)
        print()
        print_calculation(result)
        print_full_report(result, study.raw_text)


def build_result(name: str, study: StudyData, inputs: PdeInputs) -> PdeResult:
    """Build a PdeResult from study data and inputs."""
    result = calculate_pde(inputs)
    result.substance = study.compound_name
    result.cid = study.cid
    result.loael = study.loael_guess
    result.species = study.species
    result.duration_days = study.duration_days
    result.doses = study.doses
    # Extract toxicity snippets for report
    result.toxicity_snippets = re.findall(
        r'[^.]*?(?:LD50|NOAEL|LOAEL|NOEL|LOEL|mg/kg|g/kg)[^.]*\.',
        study.raw_text, re.IGNORECASE
    )[:6]
    return result


def manual_pde(
    name: str,
    noael: float,
    f1: float, f2: float, f3: float, f4: float, f5: float,
    sensitivity: Optional[float] = None,
) -> None:
    """Quick PDE from given parameters (legacy mode)."""
    cid = get_cid(name)
    compound_name = get_compound_name(cid)
    inputs = PdeInputs(
        noael=float(noael),
        f1=int(f1), f2=int(f2), f3=int(f3), f4=int(f4), f5=int(f5),
        body_weight=50,
        sensitivity_f4=sensitivity,
    )
    result = calculate_pde(inputs)
    result.substance = compound_name
    result.cid = cid
    result.generated_at = time.strftime("%Y-%m-%dT%H:%M:%S")

    print_header("PDE REPORT (Manual Mode)")
    print(f"\n  Substance: {compound_name} (CID {cid})")
    print(f"  NOAEL: {int(noael)} mg/kg/day")
    print(f"  F1={int(f1)} F2={int(f2)} F3={int(f3)} F4={int(f4)} F5={int(f5)}")
    print(f"  PDE = {result.pde_mg:.2f} mg/day = {result.pde_ug:.1f} ug/day")
    if result.sensitivity_mg is not None:
        print(f"  Sensitivity: {result.sensitivity_mg:.2f} mg/day")


# ─── CLI ─────────────────────────────────────────────────────────────

def main() -> None:
    if "--help" in sys.argv or "-h" in sys.argv or len(sys.argv) < 2:
        print(__doc__)
        return

    # --batch [--json]
    if "--batch" in sys.argv:
        json_output = "--json" in sys.argv
        args = [a for a in sys.argv[1:] if not a.startswith("--")]
        if not args:
            print("[ERROR] --batch requires a substance name", file=sys.stderr)
            sys.exit(1)
        batch_pde(args[0], json_output=json_output)
        return

    # --manual <name> [noael f1 f2 f3 f4 f5 [sensitivity]]
    if "--manual" in sys.argv:
        idx = sys.argv.index("--manual")
        args = sys.argv[idx + 1:]
        if not args:
            print("[ERROR] --manual requires a substance name", file=sys.stderr)
            sys.exit(1)
        name = args[0]
        noael = float(args[1]) if len(args) > 1 else float(input("NOAEL (mg/kg/day): "))
        f1 = float(args[2]) if len(args) > 2 else float(input("F1: "))
        f2 = float(args[3]) if len(args) > 3 else 10.0
        f3 = float(args[4]) if len(args) > 4 else float(input("F3: "))
        f4 = float(args[5]) if len(args) > 5 else float(input("F4: "))
        f5 = float(args[6]) if len(args) > 6 else 1.0
        sensitivity = float(args[7]) if len(args) > 7 else None
        manual_pde(name, noael, f1, f2, f3, f4, f5, sensitivity)
        return

    # Default: interactive auto mode
    auto_pde(sys.argv[1])


if __name__ == "__main__":
    main()
