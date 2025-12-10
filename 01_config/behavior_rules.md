# CGCA Behavior Classification Rules (Conceptual)

Each gene–cancer pair will be classified into one of:

- ONCOGENIC
- PROTECTIVE
- NEUTRAL
- RARE
- UNKNOWN

## ONCOGENIC (context)

A gene is called ONCOGENIC in a given cancer context if multiple lines of evidence agree, e.g.:

- Higher expression and/or activating mutation is associated with more aggressive biology
  (proliferation, instability, invasion signals), and/or worse outcome.
- The gene sits inside a known oncogenic pathway relevant to that tissue.

## PROTECTIVE (context)

A gene is called PROTECTIVE if:

- Higher expression is associated with more stable or less aggressive biology,
  or better outcome / more favorable subtype.
- The gene may represent a lineage/stability factor in that cancer.

Example logic: PIK3CA behaving as a stabilizing marker in some breast/TNBC contexts.

## NEUTRAL

A gene is called NEUTRAL if:

- It shows no consistent association with survival, proliferation, or known pathways
  in that cancer type after proper modeling.
- Expression and mutation status do not clearly change major biology readouts.

## RARE

A gene is called RARE if:

- The mutation frequency or expression variation is too low in that cancer to support a stable call.
- Any statistical association would be unreliable due to very small numbers.

## UNKNOWN

A gene is called UNKNOWN if:

- Data is missing or not processed for that cancer, or
- There is insufficient evidence even after evaluation.

UNKNOWN cells in the CGCA matrix mark future opportunities for deeper study.

NOTE:
These rules are conceptual. Exact numeric thresholds will be implemented in the behavior
classifier script but not exposed in this document to keep the method flexible.
