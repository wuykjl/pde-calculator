# PDE Calculator — Permitted Daily Exposure for Cleaning Validation

> ⚠️ **EDUCATIONAL USE ONLY.** PDE values MUST be reviewed by a qualified toxicologist before GMP use. See [LICENSE](LICENSE) for full disclaimer.

## What

Automated **Permitted Daily Exposure (PDE)** calculator for pharmaceutical cleaning validation.
Fetches toxicity data from PubChem, parses study parameters, and applies ICH Q3C F-factor
methodology to produce structured PDE reports — with sensitivity analysis.

**Input:** chemical name or CAS number → **Output:** PDE in mg/day + μg/day + concentration table.

## Quick Start

```bash
git clone https://github.com/wuykjl/pde-calculator.git
cd pde-calculator

# Auto mode — PubChem API lookup + interactive factor assignment
python pde_auto.py "benzyl alcohol"

# Batch mode — non-interactive, auto-accept detected values, JSON output
python pde_auto.py "methanol" --batch --json

# Manual mode — specify NOAEL + F1-F5 on command line
python pde_calc.py "benzyl alcohol" 100 5 10 5 1 1

# CAS number lookup
python pde_auto.py 100-51-6

# Run tests
python test_pde.py
```

**Dependencies:** Python 3.7+. Zero pip packages — stdlib only.

## How It Works

```
User: "benzyl alcohol"
    ↓
PubChem REST API → CID lookup → Toxicity Summary text
    ↓
Parse: species (rat), duration (90-day), doses (50, 100, 200 mg/kg)
    ↓
NOAEL auto-detection: "no effect at 200 mg/kg" → NOAEL=200
    ↓
ICH Q3C F-factor assignment:
  F1=5 (rat), F2=10 (standard), F3=5 (90-day),
  F4=1 (non-severe), F5=1 (NOAEL available)
    ↓
PDE = (200 × 50) / (5 × 10 × 5 × 1 × 1) = 40.00 mg/day
    ↓
Concentration table: @100mL = 0.40 mg/mL
Sensitivity: F4=10 → PDE = 4.00 mg/day
```

## ICH Q3C F-Factor Reference

| Factor | Meaning | Common Values |
|--------|---------|---------------|
| **F1** | Species extrapolation | Rat=5, Mouse=12, Dog=2, Human=1 |
| **F2** | Inter-individual variability | 10 (standard) |
| **F3** | Study duration | <2wk=10, 2wk-6mo=5, 6mo-1yr=2, ≥1yr=1 |
| **F4** | Severity of effect | Non-severe=1, Severe=10 |
| **F5** | NOAEL vs LOAEL | NOAEL=1, LOAEL=10 |

See [ich-q3c-factors.md](ich-q3c-factors.md) for the full reference table.

## Test Results

27 regression tests against **official ICH Q3C/Q3D PDE values**:

```
ICH Q3C Class 2: Methanol, Acetonitrile, DCM, Toluene...  (8 tests)
ICH Q3C Class 3: Ethanol, Acetone                          (2 tests)
Factor sensitivity: F1-F5 edge cases                      (9 tests)
ICH Q3D Elemental: Lead, Cadmium, Arsenic, Mercury         (4 tests)
Edge cases: custom BW, potent API                          (4 tests)
────────────────────────────────────────────────────────────
RESULTS: 27/27 passed — ALL PASS
```

## Data Source

- **PubChem REST API** (PUG + PUG View) — toxicity summary from HSDB
- **ICH Q3C (R8)** — residual solvents, Class 2 + Class 3
- **ICH Q3D (R2)** — elemental impurities, oral PDE values
- See [api-availability.md](api-availability.md) for fallback data sources

## Known Limitations

- **PubChem data quality** varies by substance — some compounds have sparse toxicity data
- **NOAEL auto-detection** is heuristic — manual review of source text is essential
- **Text parsing** may miss species/duration/dose in non-standard formats
- **No offline mode** — requires internet for PubChem API access
- **Not validated for GMP use** — this is a calculation tool, not a validated system
- **English toxicity text only** — PubChem API returns English data

## License

MIT with Medical/Pharmaceutical Use Disclaimer. See [LICENSE](LICENSE).
