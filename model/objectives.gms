*=======================================================================
* model/objectives.gms
* Complete Objective Functions & Cost Component Accounting
* Implements Equations (4)-(8) and (43)-(48) in kUSD (thousand USD)
*=======================================================================

Positive Variables
  detour_origin(n,h,t) 'Eq (48) per-origin piecewise linear detour cost (kUSD/hr)'
;

Free Variables
  V_obj          'Eq (4)/(43) discounted total social cost (kUSD)'
  C_inv(t)       'Eq (5) annual investment cost (kUSD)'
  V_pdn(t)       'Eq (6)/(44) annual PDN operating cost (kUSD)'
  V_ce(t)        'Eq (7)/(46)/(53) annual carbon emission cost (kUSD)'
  V_tn(t)        'Eq (8)/(47) annual TN operating cost (kUSD)'
  V_ce_s(t,s)    'Scenario carbon cost epigraph (kUSD)'
  CE_tot(t,s)    'Worst-case daily CO2 emission (tCO2/day)'
;

Equations
  eq_obj_total               'Eq (4)/(43) discounted total objective (kUSD)'
  eq_cost_inv(t)             'Eq (5) investment cost per stage (kUSD)'
  eq_epi_pdn(t)              'Eq (44) PDN operating cost per stage (kUSD)'
  eq_ce_daily(t,s)           'Eq (54) worst-case daily CO2 emission (tCO2/day)'
  eq_ce_blk(t,s,kce)         'Eq (7)/(53) blocked carbon cost epigraph (kUSD)'
  eq_epi_ce(t)               'Eq (46) annual carbon cost aggregation (kUSD)'
  eq_epi_vdist(n,h,t,kdist)  'Eq (48) CORRECT per-origin blocked detour cost epigraph (kUSD/hr)'
  eq_sum_vdist(h,t,s)        'Eq (48) sum of per-origin detour costs (kUSD/hr)'
  eq_epi_tn(t)               'Eq (47) annual TN operating cost (kUSD)'
;

eq_obj_total..
  V_obj =e= sum(t$ta(t), DF(t) * (C_inv(t) + V_pdn(t) + V_ce(t) + V_tn(t)));

* Eq (5): Build + Charger + PV + ESS (all in kUSD, NOT multiplied by D_s!)
eq_cost_inv(t)$ta(t)..
  C_inv(t) =e=
    sum(a$a_act(a),
      c_build_kusd(a,t) * dz_cs(a,t)
      + c_ch_kusd(a,t)  * dy_cs(a,t))
    + sum(a$a_pvess(a),
      c_pv_kusd(a,t)    * dy_pv(a,t)
      + (c_es_kusd(a,t) * dy_es(a,t))$(use_ess = 1));

* Eq (44): PDN operating cost (v_mg + ESS deg + PV curtailment)
eq_epi_pdn(t)$ta(t)..
  V_pdn(t) =e=
    sum(s$sa(s), D_s * (
      v_mg(t,s)
      + sum((a,h)$a_pvess(a),
          (c_es_op * P_es_dis(a,h,t,s))$(use_ess = 1)
          + c_pv_curt * (lam_pv(a,h,s) * y_pv(a,t) - P_pv(a,h,t,s)))));

* Eq (54): Worst-case daily CO2 emission (tCO2/day; note ci_mg in kgCO2/kWh = tCO2/MWh)
* PV_UNC_MODE=1: BUS_DUAL exact daily budget dual (om1_y, om3_y)
* PV_UNC_MODE=2: PAPER_CLOSED_FORM literal post-Eq (55) min(alpha*CI, beta*CI)
eq_ce_daily(t,s)$(ta(t) and sa(s))..
  CE_tot(t,s) =e=
    sum(h, ci_mg(h) * P_mg(h,t,s))
    + sum((a,h)$a_pvess(a),
        (alpha_pv(a,h,s) * om1_y(a,h,t,s) + beta_pv(a,s) * om3_y(a,t,s)) * lam_pv(a,h,s))$(pv_unc_mode = 1)
    + sum((a,h)$a_pvess(a),
        min(alpha_pv(a,h,s), beta_pv(a,s)) * ci_mg(h) * lam_pv(a,h,s) * y_pv(a,t))$(pv_unc_mode = 2);

* Eq (7)/(53): Blocked carbon price epigraph
* CARBON_AGG_MODE=1 (EXACT ARTICLE EQ 7/53): D_s * max_k(c_k * CE_daily + b_k)
* CARBON_AGG_MODE=2 (DIAGNOSTIC ONLY):       max_k(c_k * D_s * CE_daily + b_k)
eq_ce_blk(t,s,kce)$(ta(t) and sa(s))..
  V_ce_s(t,s) =g=
    (D_s * (c_ce_kusd(kce) * CE_tot(t,s) + b_ce_kusd(kce)))$(carbon_agg_mode = 1)
    + (c_ce_kusd(kce) * (D_s * CE_tot(t,s)) + b_ce_kusd(kce))$(carbon_agg_mode = 2);

eq_epi_ce(t)$ta(t)..
  V_ce(t) =e= sum(s$sa(s), V_ce_s(t,s));

* Eq (48) CORRECTED: Per-origin piecewise linear detour cost, then sum over origins n!
*   v_dist(h,t,s) = sum_n [ max_k { lam_dist(k) * sum_a d_tn(n,a)*P_ch(n,a,h,t) + b_dist(k) } ]
eq_epi_vdist(n,h,t,kdist)$ta(t)..
  detour_origin(n,h,t) =g=
    lam_dist(kdist) * sum(a$a_act(a), d_tn(n,a) * P_ch(n,a,h,t)) + b_dist(kdist);

eq_sum_vdist(h,t,s)$(ta(t) and sa(s))..
  v_dist(h,t,s) =e= sum(n, detour_origin(n,h,t));

* Eq (47): Annual TN operating cost (kUSD)
eq_epi_tn(t)$ta(t)..
  V_tn(t) =e= sum(s$sa(s), D_s * sum(h, v_dist(h,t,s) + v_inc(h,t)));
