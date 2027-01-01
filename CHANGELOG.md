# CHANGELOG.md

## V2_SCIENTIFIC_CORRECTION (2027-01-01)
### Fixed (Critical Mathematical & Reporting Bugs)
- **Eq. (48) Detour Cost (`model/objectives.gms`):** Replaced erroneous global `max_k sum_{n,a}` with per-origin epigraph `detour_origin(n,h,t)` summed over all origins `n`. Verified: 2 origins × 2000 km·kW = `$4` (was `$6`); fixed-decision replay `9,707.45 -> 1,712.86 kUSD`.
- **Eq. (7)/(53) Carbon Cost Aggregation (`model/sets_and_params.gms`, `model/objectives.gms`):** Changed default `CARBON_AGG_MODE` from `2` to `1` (`D_s * max_k(c_k*CE_daily + b_k)`). Verified: 200 tCO2/d × 90d = `225 kUSD` (was `713.5 kUSD`); fixed-decision replay `12,831.12 -> 4,664.46 kUSD`.
- **Eq. (36) ESS Complementarity (`model/pdn_distflow.gms`):** Added binary `u_ess(n,h,t,s)` with fixed defensible big-M (`gamma * y_es_max_mwh`, zero binary × capacity product) and locked `u_ess` in Stage-2 `RMIQCP`. Eliminated all 24 simultaneous charge/discharge violations (`3.61 MW² -> <1e-19 MW²`).
- **DistFlow Reporting & GDX Export (`model/pdn_distflow.gms`, `main.gms`):** Added `P_loss`, `Q_loss` vars; exported `P_br, Q_br, P_loss, Q_loss, p_inj, q_inj, I_sq, V_sq, detour_origin, u_ess, nu_ddu, theta_pu, lam_p, lam_m` and realized uncertainty arrays to GDX. Eliminated hardcoded `v_min=1, v_max=1, socp_res=0` fallbacks; split `socp_viol_max` and `socp_slack_max`; used `-999` / `applicable=0` when disabled.
- **ADM-CCP Algorithm (`algorithms/adm_ccp.gms`):** Added strict `modelstat`/`solvestat` gating (rejects `mstat=6` / dual failures without overwriting reference), tracks `d_nu`, `d_theta`, `d_lam`, `bilin_res_max`, `norm_diff`, and honest `stop_code`.
- **Strategy II Appendix A (`model/sets_and_params.gms`, `model/ddcdt_module.gms`, `model/strategy_variants.gms`):** Separated `b_tr_thresh_mw = 0.50` (500 kW threshold) from `B_tr_mw = 500*alpha_tr/1000` (0.10 MW at `alpha_tr=0.2`); added free probability normalization dual `lam_0(n,h,t)` to Eq. (70)–(71).
- **Strategies VI & VII (`model/sets_and_params.gms`):** Gated assumed 47-site mapping behind explicit `--ALLOW_ASSUMED_47MAP=1` flag; aborts in STRICT mode.
- **GitHub Push (`tools/push_to_github_v2.py`):** Switched to `base_tree` incremental commits to guarantee zero deletion of existing remote files.

### Added
- Frozen backup `backups/V1_ORIGINAL_AUDITED/` with 140-file SHA-256 manifest.
- `Zhang_Complete_V2.gms` (verified identical to `main.gms` to 15 sig figs on `v2_p3_d1y1`).
- Selectable `PV_UNC_MODE=1 (BUS_DUAL)` vs `PV_UNC_MODE=2 (PAPER_CLOSED_FORM)`.
- Selectable `MAP_OPT=1 (MAP_B: 24->50)`, `2 (MAP_C: 13->50)`, `3 (MAP_A: literal 19/19)`.
- Independent backward-forward sweep (BFS) AC power-flow verifier (`tests/v2_unit_tests.py`).
- All 120 `(h,t)` exact MILP Eq. (59) vs Lemma 1 LP Eq. (56) audit (`tests/v2_eq49_all120.gms`).
- 15 comprehensive Excel audit/validation workbooks in `excel_v2/`.
- `documentation_v2/AUTHOR_QUESTIONS_V2.md` (17 equation-linked technical questions).
- `README_FA.md`.

## V1_ORIGINAL_AUDITED (2026-12-31)
- Initial repository download, GDX build, GAMS implementation, and GitHub upload (`a93a0df993262adf22adbe84fb2c85c2e600585e`). Preserved read-only in `backups/V1_ORIGINAL_AUDITED/`.
