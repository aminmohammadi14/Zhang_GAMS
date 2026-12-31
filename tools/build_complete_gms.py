"""
tools/build_complete_gms.py
Assembles all modular GAMS files into a single self-contained file:
  Zhang_Complete.gms
So it can be executed directly without external $include model dependencies.
"""

import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

MODULES = [
    ("model/sets_and_params.gms", "SECTION 1: SETS, PARAMETERS, GDX DATA LOADING & MODE FLAGS"),
    ("model/ddcdt_module.gms", "SECTION 2: DDCDT (EQ 1-2) & INVESTMENT MODEL (EQ 9-17, APP A EQ 67)"),
    ("model/tn_operation.gms", "SECTION 3: TRANSPORTATION NETWORK OPERATION (EQ 37-39)"),
    ("model/pdn_distflow.gms", "SECTION 4: PDN DISTFLOW SOCP, PV & ESS OPERATION (EQ 21-36)"),
    ("model/robust_reformulation.gms", "SECTION 5: ROBUST REFORMULATIONS (PROP 1-2, LEMMA 1, EQ 62-66)"),
    ("model/objectives.gms", "SECTION 6: OBJECTIVES & COST ACCOUNTING (EQ 4-8, 43-48)"),
    ("model/strategy_variants.gms", "SECTION 7: STRATEGIES I-VII & APPENDIX A (EQ 68-71)"),
]

HEADER = """*=======================================================================
* Zhang_Complete.gms
* Single self-contained integrated GAMS implementation of:
*   "Robust Renewable Charging Station Planning with Spatio-temporal
*    Flexibility and Continuous Endogenous Uncertainty"
*   Kaizhe Zhang, Yinliang Xu, Yunhan Zheng, Dingtong Yang, Wenchuan Wu,
*   and Hongbin Sun, IEEE Trans. Transp. Electrific., 2026.
*   DOI: 10.1109/TTE.2026.3699325
*
* Source data repo: ChrisZKZ/... (commit 7664d30cdc4dcf7c068a15baadd24d8ce2697363)
* Requires: data/processed/input_data.gdx
* Auto-assembled cleanly from model/*.gms + algorithms/adm_ccp.gms + main.gms
*=======================================================================

$title Zhang et al. (2026) IEEE TTE - Complete Integrated GAMS Model

"""

def read_text(rel):
    with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as f:
        return f.read()

parts = [HEADER]
for rel, banner in MODULES:
    parts.append(f"\n*{'='*71}\n* {banner}\n* Source module: {rel}\n*{'='*71}\n")
    parts.append(read_text(rel))

# Inline main.gms solve logic with adm_ccp.gms embedded directly
main_txt = read_text("main.gms")
adm_txt = read_text("algorithms/adm_ccp.gms")

# Strip duplicate $title and $include lines from main_txt
main_lines = []
for line in main_txt.splitlines():
    s = line.strip()
    if s.startswith("$title "):
        continue
    if s.startswith('$include "model/'):
        continue
    if s == '$include "algorithms/adm_ccp.gms"':
        main_lines.append(f"\n*{'='*71}\n* SECTION 8: ALGORITHM 1 - COMBINED ADM-CCP\n* Source module: algorithms/adm_ccp.gms\n*{'='*71}\n")
        main_lines.append(adm_txt)
        continue
    main_lines.append(line)

parts.append(f"\n*{'='*71}\n* SECTION 8+: SOLVE DISPATCH, DIAGNOSTICS & GDX UNLOAD\n*{'='*71}\n")
parts.append("\n".join(main_lines) + "\n")

out_path = os.path.join(ROOT, "Zhang_Complete.gms")
with open(out_path, "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(parts))

print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)")
