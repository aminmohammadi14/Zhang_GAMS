*=======================================================================
* model/ddcdt_module.gms
* Decision-Dependent Charging Demand Transfer (DDCDT)
* Implements Equations (1) and (2):
*   W(i,j) = (1 + d(i,j)/tau_dist)^(-beta_dist) * exp(-d(i,j)/kappa_dist), i != j
*   D      = diag(W * e)
*   L^r    = D - W
*   d_ch(i,h,t) = d_ch0(i,h,t) + alpha_tr * sum_j L^r(i,j) * y_cs(j,t)
*=======================================================================

Parameters
  W_aff(n,np)  'Eq (2) mobility-consistent spatial affinity matrix'
  D_deg(n)     'Degree vector W * e'
  L_lap(n,np)  'Graph Laplacian L^r = D - W (zero row and column sums)'
  L_row_chk(n) 'Row sum diagnostic (should be ~0)'
  L_col_chk(np) 'Column sum diagnostic (should be ~0)'
;

W_aff(n,np) = 0;
W_aff(n,np)$(ord(n) <> ord(np)) =
  (1.0 + d_tn(n,np) / tau_dist)**(-beta_dist) * exp(-d_tn(n,np) / kappa_dist);

D_deg(n) = sum(np, W_aff(n,np));

L_lap(n,np) = -W_aff(n,np);
L_lap(n,n)  = D_deg(n);

L_row_chk(n)  = sum(np, L_lap(n,np));
L_col_chk(np) = sum(n,  L_lap(n,np));

* Variables for investment & DDCDT (Eqs 9-17 and Eq 1)
Binary Variables
  z_cs(n,t)     'Eq (9) binary existence indicator of RCS at node n year t'
  dz_cs(n,t)    'Eq (10) new station construction decision in year t'
  b_cs(n,t)     'Appendix A Eq (67) binary indicator: 1 iff y_cs >= 0.5 MW (Strategy II)'
;

Positive Variables
  y_cs(n,t)     'Cumulative fast charger capacity (MW)'
  dy_cs(n,t)    'Annual added fast charger capacity (MW)'
  y_pv(n,t)     'Cumulative PV capacity (MW)'
  dy_pv(n,t)    'Annual added PV capacity (MW)'
  y_es(n,t)     'Cumulative ESS energy capacity (MWh)'
  dy_es(n,t)    'Annual added ESS energy capacity (MWh)'
  d_ch(n,h,t)   'Eq (1) redistributed charging demand (MW, nonnegative)'
;

* Restrict non-candidate nodes to zero investment (Eq 9)
z_cs.fx(n,t)$(not a_act(n))  = 0;
dz_cs.fx(n,t)$(not a_act(n)) = 0;
y_cs.fx(n,t)$(not a_act(n))  = 0;
dy_cs.fx(n,t)$(not a_act(n)) = 0;
b_cs.fx(n,t)$(not a_act(n))  = 0;

* Restrict PV and ESS to PV-ESS eligible sites (and zero ESS in Strategy V)
y_pv.fx(n,t)$(not a_pvess(n))  = 0;
dy_pv.fx(n,t)$(not a_pvess(n)) = 0;
y_es.fx(n,t)$(not a_pvess(n) or use_ess = 0)  = 0;
dy_es.fx(n,t)$(not a_pvess(n) or use_ess = 0) = 0;

Equations
  eq_ddcdt_demand(n,h,t) 'Eq (1) capacity-dependent charging demand transfer'
  eq_inv_z_mono(n,t)     'Eq (10) irreversible siting z(t) >= z(t-1)'
  eq_inv_z_link(n,t)     'Eq (10) construction increment dz(t) = z(t) - z(t-1)'
  eq_inv_ycs_up(n,t)     'Eq (11) charger cumulative capacity upper bound'
  eq_inv_dycs_link(n,t)  'Eq (12) charger capacity accumulation'
  eq_inv_dycs_up(n,t)    'Eq (12) charger annual expansion limit'
  eq_inv_ypv_up(n,t)     'Eq (13) PV cumulative capacity upper bound'
  eq_inv_dypv_link(n,t)  'Eq (14) PV capacity accumulation'
  eq_inv_dypv_up(n,t)    'Eq (14) PV annual expansion limit'
  eq_inv_yes_up(n,t)     'Eq (15) ESS cumulative capacity upper bound'
  eq_inv_dyes_link(n,t)  'Eq (16) ESS capacity accumulation'
  eq_inv_dyes_up(n,t)    'Eq (16) ESS annual expansion limit'
  eq_appA_bcs_lo(n,t)    'Appendix A: b_cs = 0 if y_cs < 0.5 MW'
  eq_appA_bcs_hi(n,t)    'Appendix A: b_cs = 1 if y_cs >= 0.5 MW'
;

* Eq (1): supports Strategy I/V/VI (continuous DDU), Strategy II (binary b_cs with B_tr = 500*alpha_tr), Strategy III/VII (DIU)
eq_ddcdt_demand(n,h,t)$ta(t)..
  d_ch(n,h,t) =e= d_ch0_mw(n,h,t)
    + (alpha_tr * sum(a$a_act(a), L_lap(n,a) * y_cs(a,t)))$(use_ddcdt = 1 and strat_id <> 2)
    + (B_tr_mw  * sum(a$a_act(a), L_lap(n,a) * b_cs(a,t)))$(use_ddcdt = 1 and strat_id = 2);

* Eq (10)-(17): Investment logic (t1 uses initial zero state per Eq 17)
eq_inv_z_mono(n,t)$(a_act(n) and ta(t) and ord(t) > 1)..
  z_cs(n,t) =g= z_cs(n,t-1);

eq_inv_z_link(n,t)$(a_act(n) and ta(t))..
  dz_cs(n,t) =e= z_cs(n,t) - z_cs(n,t-1)$(ord(t) > 1);

eq_inv_ycs_up(n,t)$(a_act(n) and ta(t))..
  y_cs(n,t) =l= y_cs_max_mw * z_cs(n,t);

eq_inv_dycs_link(n,t)$(a_act(n) and ta(t))..
  dy_cs(n,t) =e= y_cs(n,t) - y_cs(n,t-1)$(ord(t) > 1);

eq_inv_dycs_up(n,t)$(a_act(n) and ta(t))..
  dy_cs(n,t) =l= dy_cs_max_mw * z_cs(n,t);

eq_inv_ypv_up(n,t)$(a_pvess(n) and ta(t))..
  y_pv(n,t) =l= y_pv_max_mw * z_cs(n,t);

eq_inv_dypv_link(n,t)$(a_pvess(n) and ta(t))..
  dy_pv(n,t) =e= y_pv(n,t) - y_pv(n,t-1)$(ord(t) > 1);

eq_inv_dypv_up(n,t)$(a_pvess(n) and ta(t))..
  dy_pv(n,t) =l= dy_pv_max_mw * z_cs(n,t);

eq_inv_yes_up(n,t)$(a_pvess(n) and ta(t) and use_ess = 1)..
  y_es(n,t) =l= y_es_max_mwh * z_cs(n,t);

eq_inv_dyes_link(n,t)$(a_pvess(n) and ta(t) and use_ess = 1)..
  dy_es(n,t) =e= y_es(n,t) - y_es(n,t-1)$(ord(t) > 1);

eq_inv_dyes_up(n,t)$(a_pvess(n) and ta(t) and use_ess = 1)..
  dy_es(n,t) =l= dy_es_max_mwh * z_cs(n,t);

* Appendix A: b_cs = 1 iff y_cs >= b_tr_thresh_mw (0.5 MW = 500 kW threshold)
eq_appA_bcs_lo(n,t)$(a_act(n) and ta(t) and strat_id = 2)..
  y_cs(n,t) =g= b_tr_thresh_mw * b_cs(n,t);

eq_appA_bcs_hi(n,t)$(a_act(n) and ta(t) and strat_id = 2)..
  y_cs(n,t) =l= b_tr_thresh_mw - 1e-4 + (y_cs_max_mw - b_tr_thresh_mw + 1e-4) * b_cs(n,t);
