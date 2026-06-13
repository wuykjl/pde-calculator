# ICH Q3C / Q3D F-Factor Reference Table

## F1 — Species Extrapolation (metabolic rate scaling)

| Species | F1 | Basis |
|---|---|---|
| Human (clinical → environmental) | 1 | Same species |
| Monkey | 3 | Closest to human |
| Dog | 2 | Similar metabolism |
| Rabbit | 2.5 | Intermediate |
| **Rat** | **5** | Default rodent |
| Mouse | 12 | Fast metabolic rate |
| Hamster | 10 | Rodent — conservative |
| Guinea pig | 5 | Similar to rat |
| Cat | 2.5 | Intermediate |
| Pig | 1.5 | Close to human |
| Chicken | 5 | Avian baseline |
| Fish | 100+ | Extreme polkilotherm |

## F2 — Inter-individual Variability

| Scenario | F2 | Rationale |
|---|---|---|
| **Standard** | **10** | General population, ICH default |
| Reduced | 5 | Homogeneous clinical trial population (justification required) |
| Pediatric | 10–15 | Developing organ systems (consider higher) |

## F3 — Study Duration

| Duration range | F3 | Examples |
|---|---|---|
| < 2 weeks | 10 | Acute / single-dose studies |
| **2 weeks – 6 months** | **5** | Sub-chronic (13-wk, 90-day studies) |
| 6 months – < 1 year | 2 | Chronic (6-month rat study) |
| ≥ 1 year | 1 | Lifetime (2-yr rat carcinogenicity) |
| Gestational (single window) | 5 | Developmental repro studies |

## F4 — Severity of Critical Effect

| Effect classification | F4 | Examples |
|---|---|---|
| **Non-severe** | **1** | Weight change, organ weight shift, clinical chemistry, mild histopathology |
| Severe | 10 | Neurotoxicity, teratogenicity, reproductive impairment, carcinogenicity, immunotoxicity, irreversible organ damage |
| Genotoxic carcinogen | 10+ | Separate risk assessment; PDE framework may not apply |

## F5 — NOAEL vs LOAEL

| Data quality | F5 | Condition |
|---|---|---|
| **NOAEL available** | **1** | Clear highest dose with no adverse effect |
| LOAEL only | 10 | Only lowest-observed-effect dose known (converts LOAEL→NOAEL approximation) |

## Quick Decision Tree

```
1. Identify species → F1
2. Standard safety factor → F2 = 10
3. Study duration → F3
   └─ <2wk=10, 2wk-6mo=5, 6mo-1yr=2, ≥1yr=1
4. Critical effect type → F4
   └─ Non-severe=1, Severe=10
5. NOAEL or LOAEL → F5
   └─ NOAEL=1, LOAEL=10
```
