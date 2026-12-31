*=======================================================================
* main.gms
* Main modular executable entry point for:
*   "Robust Renewable Charging Station Planning with Spatio-temporal
*    Flexibility and Continuous Endogenous Uncertainty"
*   (Kaizhe Zhang et al., IEEE TTE 2026, DOI: 10.1109/TTE.2026.3699325)
*
* Usage examples:
*   gams main.gms --STRATEGY=1 --RUN_TAG=strat1
*   gams main.gms --STRATEGY=1 --USE_UNC=0 --RUN_TAG=det_5yr
*   gams main.gms --STRATEGY=1 --USE_UNC=0 --T_LIMIT=1 --S_LIMIT=1 --RUN_TAG=test11
*   gams main.gms --STRATEGY=2 --RUN_TAG=strat2
*   gams main.gms --STRATEGY=3 --RUN_TAG=strat3
*   gams main.gms --STRATEGY=4 --RUN_TAG=strat4
*   gams main.gms --STRATEGY=5 --RUN_TAG=strat5
*=======================================================================

$title Zhang et al. (2026) IEEE TTE - Robust RCS Planning (Modular GAMS)

$include "model/sets_and_params.gms"
$include "model/ddcdt_module.gms"
$include "model/tn_operation.gms"
$include "model/pdn_distflow.gms"
$include "model/robust_reformulation.gms"
$include "model/objectives.gms"
$include "model/strategy_variants.gms"

* Solver configuration (configurable via --SOLVER_LP/MIP/QCP/RMIQCP/MIQCP)
* NOTE: On GAMS 54.4.0 free personal license, commercial solvers (Gurobi/CPLEX/MOSEK)
* are demo size-limited; open-source HIGHS (LP/MIP) + IPOPT (QCP/SOCP) run full-size models!
* Set --TWO_STAGE=0 --SOLVER_MIQCP=gurobi on machines with a full commercial license.
option lp      = %SOLVER_LP%;
option mip     = %SOLVER_MIP%;
option qcp     = %SOLVER_QCP%;
option rmiqcp  = %SOLVER_RMIQCP%;
option miqcp   = %SOLVER_MIQCP%;
option optcr   = 0.005;
option reslim  = 600;
option threads = 4;

* Dispatch solver according to STRATEGY, USE_UNC & TWO_STAGE
Scalar final_mstat, final_sstat, final_wall_s, s1_mstat, s1_sstat;
Scalar t0_main;
t0_main = jnow;
s1_mstat = 0; s1_sstat = 0;

$ifthenE (%USE_UNC%=0)
  Display "=== SOLVING DETERMINISTIC MODEL (USE_UNC=0) ===";
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
  m_det_mip.optfile = 1;
  solve m_det_mip using mip minimizing V_obj;
  s1_mstat = m_det_mip.modelstat; s1_sstat = m_det_mip.solvestat;
  if (m_det_mip.modelstat = 1 or m_det_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    use_socp = %USE_SOCP%;
    if (use_distflow = 1 and use_socp = 1,
      solve m_det using rmiqcp minimizing V_obj;
      final_mstat = m_det.modelstat;
      final_sstat = m_det.solvestat;
    else
      final_mstat = m_det_mip.modelstat;
      final_sstat = m_det_mip.solvestat;
    );
  else
    final_mstat = m_det_mip.modelstat;
    final_sstat = m_det_mip.solvestat;
  );
$else
  solve m_det using miqcp minimizing V_obj;
  final_mstat = m_det.modelstat;
  final_sstat = m_det.solvestat;
$endif
  final_wall_s = (jnow - t0_main) * 86400;
$elseifE (%STRATEGY%=2)
  Display "=== SOLVING STRATEGY II (Binary DDU, Appendix A Eq 67-71) ===";
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
  m_strat2_mip.optfile = 1;
  solve m_strat2_mip using mip minimizing V_obj;
  s1_mstat = m_strat2_mip.modelstat; s1_sstat = m_strat2_mip.solvestat;
  if (m_strat2_mip.modelstat = 1 or m_strat2_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    b_cs.fx(n,t)$(a_act(n) and ta(t))  = round(b_cs.l(n,t));
    use_socp = %USE_SOCP%;
    if (use_distflow = 1 and use_socp = 1,
      solve m_strat2 using rmiqcp minimizing V_obj;
      final_mstat = m_strat2.modelstat; final_sstat = m_strat2.solvestat;
    else
      final_mstat = m_strat2_mip.modelstat; final_sstat = m_strat2_mip.solvestat;
    );
  else
    final_mstat = m_strat2_mip.modelstat; final_sstat = m_strat2_mip.solvestat;
  );
$else
  solve m_strat2 using miqcp minimizing V_obj;
  final_mstat = m_strat2.modelstat; final_sstat = m_strat2.solvestat;
$endif
  final_wall_s = (jnow - t0_main) * 86400;
$elseifE (%STRATEGY%=4)
  Display "=== SOLVING STRATEGY IV (Stochastic Eq 66) ===";
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
  m_strat4_mip.optfile = 1;
  solve m_strat4_mip using mip minimizing V_obj;
  s1_mstat = m_strat4_mip.modelstat; s1_sstat = m_strat4_mip.solvestat;
  if (m_strat4_mip.modelstat = 1 or m_strat4_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    use_socp = %USE_SOCP%;
    if (use_distflow = 1 and use_socp = 1,
      solve m_strat4 using rmiqcp minimizing V_obj;
      final_mstat = m_strat4.modelstat; final_sstat = m_strat4.solvestat;
    else
      final_mstat = m_strat4_mip.modelstat; final_sstat = m_strat4_mip.solvestat;
    );
  else
    final_mstat = m_strat4_mip.modelstat; final_sstat = m_strat4_mip.solvestat;
  );
$else
  solve m_strat4 using miqcp minimizing V_obj;
  final_mstat = m_strat4.modelstat; final_sstat = m_strat4.solvestat;
$endif
  final_wall_s = (jnow - t0_main) * 86400;
$else
  Display "=== SOLVING ROBUST CONTINUOUS DDU MODEL VIA ALGORITHM 1 (ADM-CCP) ===";
$include "algorithms/adm_ccp.gms"
  final_mstat = last_mstat;
  final_sstat = last_sstat;
  final_wall_s = total_elapsed_s;
$endif

*-----------------------------------------------------------------------
* Post-solve Cost Accounting & Physics Feasibility Diagnostics
*-----------------------------------------------------------------------
Parameters
  rep_summary(*)       'Summary costs (kUSD) and run metadata'
  rep_annual(t,*)      'Annual undiscounted and discounted costs (kUSD)'
  rep_ycs_kw(n,t)      'Cumulative charger capacity (kW)'
  rep_ypv_kw(n,t)      'Cumulative PV capacity (kW)'
  rep_yes_kwh(n,t)     'Cumulative ESS capacity (kWh)'
  rep_cap_yr(t,*)      'System total capacities by year'
  rep_socp_res_max     'Max DistFlow SOCP relaxation residual (pu^2)'
  rep_ess_comp_max     'Max ESS charge*discharge complementarity (MW^2)'
  rep_dch_cons_max     'Max DDCDT demand conservation error (MW)'
  rep_v_min_pu         'Minimum nodal voltage across all active (b,h,t,s) (pu)'
  rep_v_max_pu         'Maximum nodal voltage across all active (b,h,t,s) (pu)'
;

rep_summary('strategy')     = strat_id;
rep_summary('total_kusd')   = V_obj.l;
rep_summary('inv_kusd')     = sum(t$ta(t), DF(t) * C_inv.l(t));
rep_summary('pdn_kusd')     = sum(t$ta(t), DF(t) * V_pdn.l(t));
rep_summary('ce_kusd')      = sum(t$ta(t), DF(t) * V_ce.l(t));
rep_summary('tn_kusd')      = sum(t$ta(t), DF(t) * V_tn.l(t));
rep_summary('inv_undisc')   = sum(t$ta(t), C_inv.l(t));
rep_summary('pdn_undisc')   = sum(t$ta(t), V_pdn.l(t));
rep_summary('ce_undisc')    = sum(t$ta(t), V_ce.l(t));
rep_summary('tn_undisc')    = sum(t$ta(t), V_tn.l(t));
rep_summary('model_stat')   = final_mstat;
rep_summary('solver_stat')  = final_sstat;
rep_summary('wall_time_s')  = final_wall_s;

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

rep_ycs_kw(n,t)$(a_act(n) and ta(t))     = y_cs.l(n,t) * 1000.0;
rep_ypv_kw(n,t)$(a_pvess(n) and ta(t))   = y_pv.l(n,t) * 1000.0;
rep_yes_kwh(n,t)$(a_pvess(n) and ta(t))  = y_es.l(n,t) * 1000.0;

rep_cap_yr(t,'ch_kw')  = sum(n$a_act(n),   y_cs.l(n,t) * 1000.0)$ta(t);
rep_cap_yr(t,'pv_kw')  = sum(n$a_pvess(n), y_pv.l(n,t) * 1000.0)$ta(t);
rep_cap_yr(t,'es_kwh') = sum(n$a_pvess(n), y_es.l(n,t) * 1000.0)$ta(t);

* Diagnostics
rep_dch_cons_max = smax((h,t)$ta(t), abs(sum(n, d_ch.l(n,h,t)) - d_ch0_tot(h,t)));
rep_ess_comp_max = smax((a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)), P_es_ch.l(a,h,t,s) * P_es_dis.l(a,h,t,s));
if (use_distflow = 1 and use_socp = 1,
  rep_socp_res_max = smax((br(b,bp),h,t,s)$(ta(t) and sa(s)),
    abs(V_sq.l(b,h,t,s) * I_sq.l(b,bp,h,t,s)
        - sqr(P_br.l(b,bp,h,t,s)/S_base_MVA)
        - sqr(Q_br.l(b,bp,h,t,s)/S_base_MVA)));
  rep_v_min_pu = sqrt(smin((b,h,t,s)$(ta(t) and sa(s)), max(0, V_sq.l(b,h,t,s))));
  rep_v_max_pu = sqrt(smax((b,h,t,s)$(ta(t) and sa(s)), max(0, V_sq.l(b,h,t,s))));
else
  rep_socp_res_max = 0;
  rep_v_min_pu = 1;
  rep_v_max_pu = 1;
);

rep_summary('dch_cons_max_mw') = rep_dch_cons_max;
rep_summary('ess_comp_max')    = rep_ess_comp_max;
rep_summary('socp_res_max')    = rep_socp_res_max;
rep_summary('v_min_pu')        = rep_v_min_pu;
rep_summary('v_max_pu')        = rep_v_max_pu;

Display rep_summary, rep_annual, rep_cap_yr;

Execute_Unload "%RESDIR%/res_%RUN_TAG%.gdx",
  rep_summary, rep_annual, rep_ycs_kw, rep_ypv_kw, rep_yes_kwh, rep_cap_yr,
  z_cs, dz_cs, y_cs, dy_cs, y_pv, dy_pv, y_es, dy_es, d_ch,
  P_ch, P_sh, P_mg, Q_mg, P_pv, P_es_ch, P_es_dis, e_es, V_sq, I_sq,
  v_mg, v_inc, v_dist, V_ce_s, CE_tot, C_inv, V_pdn, V_ce, V_tn, V_obj,
  L_lap, L_row_chk, L_col_chk, map_tn_pdn;
