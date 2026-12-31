*=======================================================================
* build_gdx.gms
* Compiles processed CSV/INC data into:
*   - data/processed/input_data.gdx   (STRICTLY optimizer inputs)
*   - data/benchmark/benchmark.gdx    (STRICTLY validation targets)
*=======================================================================

Sets
  n     '47 Transportation network nodes' / n1*n47 /
  b     '69 Distribution network buses'   / b1*b69 /
  t     '5 Planning years'                / t1*t5 /
  s     '4 Representative days per year'  / s1*s4 /
  h     '24 Hourly periods per day'       / h1*h24 /
  kce   'Published carbon pricing blocks' / k1*k3 /
;
Alias (n,np), (b,bp);

$include "data/processed/distance_matrix.inc"
$include "data/processed/charging_demand.inc"
$include "data/processed/ieee69bus.inc"
$include "data/processed/typical_load.inc"
$include "data/processed/market_data.inc"
$include "data/processed/evcs_costs.inc"

* Candidate sets from Fig. 4 & cluster_summary.xlsx
Set a_cand(n) '13 Candidate EVCS TN nodes (Fig. 4)' /
  n2, n6, n8, n13, n15, n18, n21, n24, n27, n35, n37, n41, n43
/;

Set b_pvess(b) '8 EVCS-PV-ESS candidate PDN buses (Fig. 4 green dots & Cap_pv_cap_ess_detailed.xlsx)' /
  b10, b19, b23, b35, b46, b50, b57, b65
/;

Set b_evcs_only(b) '5 EVCS-only candidate PDN buses (Fig. 4 red dots)' /
  b5, b15, b27, b31, b39
/;

* Unload strictly optimizer inputs
Execute_Unload "data/processed/input_data.gdx",
  n, b, t, s, h, kce, br, a_cand, b_pvess, b_evcs_only,
  d_tn_raw, d_ch0_kw, r_raw, x_raw, p_load_wt, q_load_wt,
  p_ieee_kw, q_ieee_kvar, p_ieee_tot_kw, q_ieee_tot_kvar, pf_ratio_qp,
  p_load_typ_mw, ci_mg, c_mg_mwh, c_ce_pub, b_ce_pub,
  c_build_pub, c_ch_pub;

* Now load and unload strictly benchmark targets (separate GDX!)
$include "data/benchmark/benchmark_data.inc"

Execute_Unload "data/benchmark/benchmark.gdx",
  b_strat, b_metric, tbl2_pub, ycs_pub, ypv_pub, yes_pub;

Display "GDX build completed successfully!";
