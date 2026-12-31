# Zhang_GAMS

Independent, reproducible GAMS implementation of:

> K. Zhang, Y. Xu, Y. Zheng, D. Yang, W. Wu, and H. Sun,  
> **"Robust Renewable Charging Station Planning with Spatio-temporal Flexibility and Continuous Endogenous Uncertainty,"**  
> *IEEE Transactions on Transportation Electrification*, 2026, DOI: `10.1109/TTE.2026.3699325`.

## Reference Source Repository
- Original authors' repository: `https://github.com/ChrisZKZ/Data-for-47-node-transportation-system-and-69-node-distribution-system`
- Reference commit SHA: `7664d30cdc4dcf7c068a15baadd24d8ce2697363` (2026-09-27)
- All 14 raw files are preserved verbatim under `data/raw/` with verified SHA-256 checksums (`documentation/data_inventory.csv`).

## Repository Structure
- `data/raw/` — Untouched original authors' files (14 files).
- `data/processed/` — Optimizer inputs ONLY (`input_data.gdx`, CSVs, `.inc` files).
- `data/benchmark/` — Published optimization results ONLY (`benchmark.gdx`, CSVs). Never fed into the optimizer.
- `model/` — Modular GAMS equations:
  - `sets_and_params.gms` — Sets, parameters, GDX loading, STRICT/EXPLORATORY flags, configurable TN–PDN mapping.
  - `ddcdt_module.gms` — Equations (1)–(2), (9)–(17), Appendix A Eq. (67).
  - `tn_operation.gms` — Equations (37)–(39).
  - `pdn_distflow.gms` — Equations (21)–(36) (DistFlow + rotated SOCP).
  - `robust_reformulation.gms` — Equations (3), (40)–(65) (Propositions 1–2 exact scaled duals, Lemma 1 dual LP, Eq. 62 inner ADM, Eq. 63–65 outer CCP DC convexification, Eq. 66 stochastic).
  - `objectives.gms` — Equations (4)–(8), (43)–(48) in `kUSD`, `MW`, `MWh`, `tCO2`.
  - `strategy_variants.gms` — All 7 strategies incl. Appendix A (68)–(71) McCormick reformulation.
- `algorithms/adm_ccp.gms` — Algorithm 1: Combined ADM-CCP loop with CSV/GDX logging.
- `main.gms` — Modular executable entry point.
- `Zhang_Complete.gms` — Single self-contained integrated GAMS model.
- `tools/` — Python data preparation, GDX builder, validation & Excel generator.
- `tests/` — Automated verification tests (`TEST 01`–`TEST 20`).
- `documentation/` — `equation_mapping.csv`, `parameters.csv`, `missing_parameters.csv`, `data_inventory.csv`, `AUTHOR_QUESTIONS.md`.

## Requirements
- **GAMS** 54.x (or compatible 40+ version)
- **Solvers:**
  - Full commercial license: `--TWO_STAGE=0 --SOLVER_MIQCP=gurobi` (direct single-stage MIQCP, matching the paper).
  - Free/personal license (tested on GAMS 54.4.0): `--TWO_STAGE=1` (default) uses open-source **HiGHS** for LP/MIP binary siting + **IPOPT** for exact DistFlow SOCP (`RMIQCP`/`QCP`).
- **Python** (GMSPython or Python 3.10+) with `numpy`, `pandas`, `openpyxl` (for data prep, validation, and Excel export only; all optimization runs in GAMS).

## Quick Start
```powershell
# 1. Prepare processed inputs and benchmark files
C:\GAMS\54\GMSPython\python.exe tools\prepare_data.py

# 2. Build input_data.gdx and benchmark.gdx
C:\GAMS\54\gams.exe tools\build_gdx.gms curdir=.

# 3. Run Strategy I (5-year, 4-day, ADM-CCP)
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=1 --RUN_TAG=strat1

# 4. Run other strategies (2..7) or deterministic check
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=1 --USE_UNC=0 --RUN_TAG=det_5yr
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=2 --RUN_TAG=strat2
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=3 --RUN_TAG=strat3
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=4 --RUN_TAG=strat4
C:\GAMS\54\gams.exe main.gms curdir=. --STRATEGY=5 --RUN_TAG=strat5

# 5. Run standalone integrated file
C:\GAMS\54\gams.exe Zhang_Complete.gms curdir=. --STRATEGY=1 --RUN_TAG=complete_s1
```

## Key Scientific Audit Findings
See `documentation/AUTHOR_QUESTIONS.md` and `documentation/missing_parameters.csv` for complete disclosure of unpublished or conflicting items (M01–M16), notably:
- **M03 (TN–PDN mapping):** Fig. 4 caption duplicates bus `19` (`13-19` and `24-19`) and omits bus `50`, whereas Fig. 4 diagram and `Cap_pv_cap_ess_detailed.xlsx` include bus `50` as an active EVCS-PV-ESS bus (`MAP_OPT=1/2/3`).
- **M01/M02 (DDCDT `alpha_tr` & distance units):** Raw matrix + `alpha_tr = 0.2` closely matches Fig. 6/7 and Table IV infeasibility boundary (`beta <= 1.0`), whereas 3-node example matches `alpha_tr = 1.0`.
- **M06 (Investment cost reconciliation):** `EVCS_ycs_cost_detailed.xlsx` exhibits an undocumented exact `0.9^(t-1)` annual decay on charger unit cost. Even at lower bounds ($190/kW PV, $100/kWh ESS), discounted Strategy I investment using published capacities is 14,061 kUSD vs. 12,180 kUSD in Table II.
- **M07 (Carbon pricing blocks):** Excel sheet ends with `"..."` after block `k=3` (`0.04 $/kgCO2`, `-6500 $`).
- **M04/M08 (Missing arrays):** PV capacity factor profile and exact uncertainty draws are absent from the public repository.
