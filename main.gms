*=======================================================================
* main.gms  (V2 Scientific Correction)
* Main modular executable entry point for:
*   "Robust Renewable Charging Station Planning with Spatio-temporal
*    Flexibility and Continuous Endogenous Uncertainty"
*   (Kaizhe Zhang et al., IEEE TTE 2026, DOI: 10.1109/TTE.2026.3699325)
*
* Key V2 scientific corrections over V1_ORIGINAL_AUDITED:
*   1. Eq (48) per-origin detour epigraph: detour_origin(n,h,t), then sum_n
*   2. Eq (7)/(53) default CARBON_AGG_MODE=1: D_s * max_k(c_k*CE + b_k)
*   3. Eq (36) exact binary ESS complementarity u_ess(a,h,t,s) (USE_ESS_BIN=1)
*   4. PV uncertainty selectable: PV_UNC_MODE=1 (BUS_DUAL) / 2 (PAPER_CLOSED_FORM)
*   5. Full DistFlow GDX export: P_br, Q_br, P_loss, Q_loss, I_sq, V_sq
*   6. Honest voltage & SOCP reporting: real V_min/V_max, separate viol & slack, NA flag
*   7. Full ADM-CCP status gating (never accept mstat=6 / failed dual iterates)
*   8. Strategy II Eq (67) B_tr=500*alpha_tr vs 500 kW threshold + Eq (70) lam_0
*   9. Non-destructive results_v2/ output folder
*=======================================================================

$title Zhang et al. (2026) IEEE TTE - Robust RCS Planning (V2 Scientific Correction)

$include "model/sets_and_params.gms"
$include "model/ddcdt_module.gms"
$include "model/tn_operation.gms"
$include "model/pdn_distflow.gms"
$include "model/robust_reformulation.gms"
$include "model/objectives.gms"
$include "model/strategy_variants.gms"

option lp      = %SOLVER_LP%;
option mip     = %SOLVER_MIP%;
option qcp     = %SOLVER_QCP%;
option rmiqcp  = %SOLVER_RMIQCP%;
option miqcp   = %SOLVER_MIQCP%;
option optcr   = 0.01;
option reslim  = 300;
option threads = 4;

Scalar
  final_mstat, final_sstat, final_objest, final_wall_s,
  final_numequ, final_numvar, final_numbin,
  s1_mstat, s1_sstat, v2_stop_code, t0_main, valid_sol
;
t0_main = jnow;
s1_mstat = 0; s1_sstat = 0; valid_sol = 0; v2_stop_code = 0;
final_mstat = 0; final_sstat = 0; final_objest = 0;
final_numequ = 0; final_numvar = 0; final_numbin = 0;

$ifthenE (%USE_UNC%=0)
  Display "=== V2: SOLVING DETERMINISTIC MODEL (USE_UNC=0) ===";
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
  m_det_mip.optfile = 1;
  solve m_det_mip using mip minimizing V_obj;
  s1_mstat = m_det_mip.modelstat; s1_sstat = m_det_mip.solvestat;
  final_numequ = m_det_mip.numequ; final_numvar = m_det_mip.numvar; final_numbin = m_det_mip.numdvar;
  final_objest = m_det_mip.objest;
  if (m_det_mip.modelstat = 1 or m_det_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    if (use_ess = 1 and use_ess_bin = 1,
      u_ess.fx(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)) = round(u_ess.l(a,h,t,s));
    );
    use_socp = %USE_SOCP%;
    if (use_distflow = 1 and use_socp = 1,
      m_det.optfile = 1;
      solve m_det using rmiqcp minimizing V_obj;
      final_mstat  = m_det.modelstat; final_sstat = m_det.solvestat;
      final_objest = m_det.objest;
      final_numequ = m_det.numequ; final_numvar = m_det.numvar; final_numbin = m_det.numdvar;
      if (final_mstat = 1 or final_mstat = 2 or final_mstat = 7, valid_sol = 1; v2_stop_code = 1;);
    else
      final_mstat = m_det_mip.modelstat; final_sstat = m_det_mip.solvestat;
      valid_sol = 1; v2_stop_code = 1;
    );
  else
    final_mstat = m_det_mip.modelstat; final_sstat = m_det_mip.solvestat;
    v2_stop_code = 4;
  );
$else
  solve m_det using miqcp minimizing V_obj;
  final_mstat  = m_det.modelstat; final_sstat = m_det.solvestat;
  final_objest = m_det.objest;
  final_numequ = m_det.numequ; final_numvar = m_det.numvar; final_numbin = m_det.numdvar;
  if (final_mstat = 1 or final_mstat = 2 or final_mstat = 8, valid_sol = 1; v2_stop_code = 1;);
$endif
  final_wall_s = (jnow - t0_main) * 86400;
$elseifE (%STRATEGY%=2)
  Display "=== V2: SOLVING STRATEGY II (Binary DDU, Appendix A Eq 67-71) ===";
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
  m_strat2_mip.optfile = 1;
  solve m_strat2_mip using mip minimizing V_obj;
  s1_mstat = m_strat2_mip.modelstat; s1_sstat = m_strat2_mip.solvestat;
  final_numequ = m_strat2_mip.numequ; final_numvar = m_strat2_mip.numvar; final_numbin = m_strat2_mip.numdvar;
  final_objest = m_strat2_mip.objest;
  if (m_strat2_mip.modelstat = 1 or m_strat2_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    b_cs.fx(n,t)$(a_act(n) and ta(t))  = round(b_cs.l(n,t));
    if (use_ess = 1 and use_ess_bin = 1,
      u_ess.fx(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)) = round(u_ess.l(a,h,t,s));
    );
    use_socp = %USE_SOCP%;
    if (use_distflow = 1 and use_socp = 1,
      m_strat2.optfile = 1;
      solve m_strat2 using rmiqcp minimizing V_obj;
      final_mstat = m_strat2.modelstat; final_sstat = m_strat2.solvestat;
      final_objest = m_strat2.objest;
      final_numequ = m_strat2.numequ; final_numvar = m_strat2.numvar; final_numbin = m_strat2.numdvar;
      if (final_mstat = 1 or final_mstat = 2 or final_mstat = 7, valid_sol = 1; v2_stop_code = 1;);
    else
      final_mstat = m_strat2_mip.modelstat; final_sstat = m_strat2_mip.solvestat;
      valid_sol = 1; v2_stop_code = 1;
    );
  else
    final_mstat = m_strat2_mip.modelstat; final_sstat = m_strat2_mip.solvestat;
    v2_stop_code = 4;
  );
$else
  solve m_strat2 using miqcp minimizing V_obj;
  final_mstat = m_strat2.modelstat; final_sstat = m_strat2.solvestat;
  final_objest = m_strat2.objest;
  final_numequ = m_strat2.numequ; final_numvar = m_strat2.numvar; final_numbin = m_strat2.numdvar;
  if (final_mstat = 1 or final_mstat = 2 or final_mstat = 8, valid_sol = 1; v2_stop_code = 1;);
$endif
  final_wall_s = (jnow - t0_main) * 86400;
$elseifE (%STRATEGY%=4)
  Display "=== V2: SOLVING STRATEGY IV (Stochastic Eq 66) ===";
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
  m_strat4_mip.optfile = 1;
  solve m_strat4_mip using mip minimizing V_obj;
  s1_mstat = m_strat4_mip.modelstat; s1_sstat = m_strat4_mip.solvestat;
  final_numequ = m_strat4_mip.numequ; final_numvar = m_strat4_mip.numvar; final_numbin = m_strat4_mip.numdvar;
  final_objest = m_strat4_mip.objest;
  if (m_strat4_mip.modelstat = 1 or m_strat4_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    if (use_ess = 1 and use_ess_bin = 1,
      u_ess.fx(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)) = round(u_ess.l(a,h,t,s));
    );
    use_socp = %USE_SOCP%;
    if (use_distflow = 1 and use_socp = 1,
      m_strat4.optfile = 1;
      solve m_strat4 using rmiqcp minimizing V_obj;
      final_mstat = m_strat4.modelstat; final_sstat = m_strat4.solvestat;
      final_objest = m_strat4.objest;
      final_numequ = m_strat4.numequ; final_numvar = m_strat4.numvar; final_numbin = m_strat4.numdvar;
      if (final_mstat = 1 or final_mstat = 2 or final_mstat = 7, valid_sol = 1; v2_stop_code = 1;);
    else
      final_mstat = m_strat4_mip.modelstat; final_sstat = m_strat4_mip.solvestat;
      valid_sol = 1; v2_stop_code = 1;
    );
  else
    final_mstat = m_strat4_mip.modelstat; final_sstat = m_strat4_mip.solvestat;
    v2_stop_code = 4;
  );
$else
  solve m_strat4 using miqcp minimizing V_obj;
  final_mstat = m_strat4.modelstat; final_sstat = m_strat4.solvestat;
  final_objest = m_strat4.objest;
  final_numequ = m_strat4.numequ; final_numvar = m_strat4.numvar; final_numbin = m_strat4.numdvar;
  if (final_mstat = 1 or final_mstat = 2 or final_mstat = 8, valid_sol = 1; v2_stop_code = 1;);
$endif
  final_wall_s = (jnow - t0_main) * 86400;
$else
  Display "=== V2: SOLVING ROBUST CONTINUOUS DDU MODEL VIA ALGORITHM 1 (ADM-CCP) ===";
$include "algorithms/adm_ccp.gms"
  final_mstat  = last_mstat;
  final_sstat  = last_sstat;
  final_objest = last_objest;
  final_numequ = last_numequ;
  final_numvar = last_numvar;
  final_numbin = last_numbin;
  final_wall_s = total_elapsed_s;
  v2_stop_code = stop_code;
  if (adm_fail_flag = 0 and (final_mstat = 1 or final_mstat = 2 or final_mstat = 7 or final_mstat = 8),
    valid_sol = 1;
  );
$endif

*-----------------------------------------------------------------------
* Honest Post-Solve Accounting & Physics Feasibility Diagnostics
* NEVER hardcode 0 for SOCP residual or 1 for voltages when disabled!
*-----------------------------------------------------------------------
Parameters
  rep_summary(*)       'Summary costs (kUSD), solver metadata & physics diagnostics'
  rep_annual(t,*)      'Annual undiscounted and discounted costs (kUSD)'
  rep_ycs_kw(n,t)      'Cumulative charger capacity (kW)'
  rep_ypv_kw(n,t)      'Cumulative PV capacity (kW)'
  rep_yes_kwh(n,t)     'Cumulative ESS capacity (kWh)'
  rep_cap_yr(t,*)      'System total capacities by year'
  rep_detour_disc      'Discounted detour cost component (kUSD)'
  rep_inc_disc         'Discounted DR incentive cost component (kUSD)'
  rep_socp_viol_max    'SOCP violation: max(0, P^2+Q^2-V*I) [pu^2]'
  rep_socp_slack_max   'SOCP relaxation slack: max(0, V*I-P^2-Q^2) [pu^2]'
  rep_ess_comp_max     'Max ESS charge*discharge product (MW^2)'
  rep_ess_comp_cnt     'Count of ESS simultaneous ch/dis records (>1e-6 MW^2)'
  rep_dch_cons_max     'Max DDCDT demand conservation error (MW)'
  rep_v_min_pu         'REAL minimum nodal voltage (pu) when DistFlow=1; -999 if NA'
  rep_v_max_pu         'REAL maximum nodal voltage (pu) when DistFlow=1; -999 if NA'
  rep_isq_max          'Max squared branch current I_sq (pu^2) when SOCP=1; -999 if NA'
  rep_ploss_tot_mwh    'Total discounted active line losses (MWh) when SOCP=1'
;

rep_detour_disc = sum((t,s)$(ta(t) and sa(s)), DF(t) * D_s * sum(h, v_dist.l(h,t,s)));
rep_inc_disc    = sum((t,s)$(ta(t) and sa(s)), DF(t) * D_s * sum(h, v_inc.l(h,t)));

rep_summary('strategy')         = strat_id;
rep_summary('valid_sol')        = valid_sol;
rep_summary('stop_code')        = v2_stop_code;
rep_summary('model_stat')       = final_mstat;
rep_summary('solver_stat')      = final_sstat;
rep_summary('s1_model_stat')    = s1_mstat;
rep_summary('s1_solver_stat')   = s1_sstat;
rep_summary('obj_est')          = final_objest;
rep_summary('abs_gap')          = abs(V_obj.l - final_objest);
rep_summary('rel_gap_pct')      = 100 * abs(V_obj.l - final_objest) / max(1e-9, abs(V_obj.l));
rep_summary('num_equ')          = final_numequ;
rep_summary('num_var')          = final_numvar;
rep_summary('num_bin')          = final_numbin;
rep_summary('active_years')     = card(ta);
rep_summary('active_days')      = card(sa);
rep_summary('modeled_hours')    = card(ta) * card(sa) * card(h);
rep_summary('use_distflow')     = use_distflow;
rep_summary('use_socp')         = use_socp;
rep_summary('use_ess')          = use_ess;
rep_summary('use_ess_bin')      = use_ess_bin;
rep_summary('carbon_agg_mode')  = carbon_agg_mode;
rep_summary('pv_unc_mode')      = pv_unc_mode;
rep_summary('map_opt')          = map_opt;
rep_summary('two_stage')        = %TWO_STAGE%;
rep_summary('total_kusd')       = V_obj.l;
rep_summary('inv_kusd')         = sum(t$ta(t), DF(t) * C_inv.l(t));
rep_summary('pdn_kusd')         = sum(t$ta(t), DF(t) * V_pdn.l(t));
rep_summary('ce_kusd')          = sum(t$ta(t), DF(t) * V_ce.l(t));
rep_summary('tn_kusd')          = sum(t$ta(t), DF(t) * V_tn.l(t));
rep_summary('tn_detour_kusd')   = rep_detour_disc;
rep_summary('tn_inc_kusd')      = rep_inc_disc;
rep_summary('inv_undisc')       = sum(t$ta(t), C_inv.l(t));
rep_summary('pdn_undisc')       = sum(t$ta(t), V_pdn.l(t));
rep_summary('ce_undisc')        = sum(t$ta(t), V_ce.l(t));
rep_summary('tn_undisc')        = sum(t$ta(t), V_tn.l(t));
rep_summary('wall_time_s')      = final_wall_s;

rep_annual(t,'DF')          = DF(t)$ta(t);
rep_annual(t,'inv_undisc')  = C_inv.l(t)$ta(t);
rep_annual(t,'pdn_undisc')  = V_pdn.l(t)$ta(t);
rep_annual(t,'ce_undisc')   = V_ce.l(t)$ta(t);
rep_annual(t,'tn_undisc')   = V_tn.l(t)$ta(t);
rep_annual(t,'tot_undisc')  = (C_inv.l(t)+V_pdn.l(t)+V_ce.l(t)+V_tn.l(t))$ta(t);
rep_annual(t,'inv_disc')    = (DF(t)*C_inv.l(t))$ta(t);
rep_annual(t,'pdn_disc')    = (DF(t)*V_pdn.l(t))$ta(t);
rep_annual(t,'ce_disc')     = (DF(t)*V_ce.l(t))$ta(t);
rep_annual(t,'tn_disc')     = (DF(t)*V_tn.l(t))$ta(t);
rep_annual(t,'tot_disc')    = (DF(t)*(C_inv.l(t)+V_pdn.l(t)+V_ce.l(t)+V_tn.l(t)))$ta(t);

rep_ycs_kw(n,t)$(a_act(n) and ta(t))    = y_cs.l(n,t) * 1000.0;
rep_ypv_kw(n,t)$(a_pvess(n) and ta(t))  = y_pv.l(n,t) * 1000.0;
rep_yes_kwh(n,t)$(a_pvess(n) and ta(t)) = y_es.l(n,t) * 1000.0;

rep_cap_yr(t,'ch_kw')  = sum(n$a_act(n),   y_cs.l(n,t) * 1000.0)$ta(t);
rep_cap_yr(t,'pv_kw')  = sum(n$a_pvess(n), y_pv.l(n,t) * 1000.0)$ta(t);
rep_cap_yr(t,'es_kwh') = sum(n$a_pvess(n), y_es.l(n,t) * 1000.0)$ta(t);

* Diagnostics (strictly honest!)
rep_dch_cons_max = smax((h,t)$ta(t), abs(sum(n, d_ch.l(n,h,t)) - d_ch0_tot(h,t)));
rep_ess_comp_max = smax((a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)), P_es_ch.l(a,h,t,s) * P_es_dis.l(a,h,t,s));
rep_ess_comp_cnt = sum((a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and (P_es_ch.l(a,h,t,s) * P_es_dis.l(a,h,t,s) > 1e-6)), 1);

if (use_distflow = 1,
  rep_v_min_pu = sqrt(smin((b,h,t,s)$(ta(t) and sa(s)), max(0, V_sq.l(b,h,t,s))));
  rep_v_max_pu = sqrt(smax((b,h,t,s)$(ta(t) and sa(s)), max(0, V_sq.l(b,h,t,s))));
  rep_summary('distflow_v_applicable') = 1;
else
  rep_v_min_pu = -999;
  rep_v_max_pu = -999;
  rep_summary('distflow_v_applicable') = 0;
);

if (use_distflow = 1 and use_socp = 1,
  rep_socp_viol_max = smax((br(b,bp),h,t,s)$(ta(t) and sa(s)),
    max(0, sqr(P_br.l(b,bp,h,t,s)/S_base_MVA) + sqr(Q_br.l(b,bp,h,t,s)/S_base_MVA)
           - V_sq.l(b,h,t,s) * I_sq.l(b,bp,h,t,s)));
  rep_socp_slack_max = smax((br(b,bp),h,t,s)$(ta(t) and sa(s)),
    max(0, V_sq.l(b,h,t,s) * I_sq.l(b,bp,h,t,s)
           - sqr(P_br.l(b,bp,h,t,s)/S_base_MVA) - sqr(Q_br.l(b,bp,h,t,s)/S_base_MVA)));
  rep_isq_max = smax((br(b,bp),h,t,s)$(ta(t) and sa(s)), I_sq.l(b,bp,h,t,s));
  rep_ploss_tot_mwh = sum((br(b,bp),h,t,s)$(ta(t) and sa(s)), D_s * P_loss.l(b,bp,h,t,s));
  rep_summary('socp_applicable') = 1;
else
  rep_socp_viol_max  = -999;
  rep_socp_slack_max = -999;
  rep_isq_max        = -999;
  rep_ploss_tot_mwh  = -999;
  rep_summary('socp_applicable') = 0;
);

rep_summary('dch_cons_max_mw')  = rep_dch_cons_max;
rep_summary('ess_comp_max')     = rep_ess_comp_max;
rep_summary('ess_comp_cnt')     = rep_ess_comp_cnt;
rep_summary('socp_viol_max')    = rep_socp_viol_max;
rep_summary('socp_slack_max')   = rep_socp_slack_max;
rep_summary('v_min_pu')         = rep_v_min_pu;
rep_summary('v_max_pu')         = rep_v_max_pu;
rep_summary('isq_max_pu2')      = rep_isq_max;
rep_summary('ploss_tot_mwh')    = rep_ploss_tot_mwh;

Display rep_summary, rep_annual, rep_cap_yr;

Execute_Unload "%RESDIR%/res_%RUN_TAG%.gdx",
  rep_summary, rep_annual, rep_ycs_kw, rep_ypv_kw, rep_yes_kwh, rep_cap_yr,
  z_cs, dz_cs, y_cs, dy_cs, y_pv, dy_pv, y_es, dy_es, u_ess, b_cs, d_ch,
  P_ch, P_sh, detour_origin,
  P_mg, Q_mg, p_inj, q_inj, P_br, Q_br, P_loss, Q_loss, V_sq, I_sq,
  P_pv, P_es_ch, P_es_dis, e_es,
  v_mg, v_inc, v_dist, V_ce_s, CE_tot, C_inv, V_pdn, V_ce, V_tn, V_obj,
  nu_ddu, theta_pu, lam_p, lam_m,
  alpha_pv, beta_pv, alpha_ch, beta_ch, lam_pv,
  L_lap, L_row_chk, L_col_chk, map_tn_pdn, br, r_pu, x_pu, S_base_MVA, V_base_kV;
