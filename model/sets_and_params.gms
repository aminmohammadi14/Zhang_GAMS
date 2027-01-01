*=======================================================================
* model/sets_and_params.gms
* Core sets, aliases, configurable execution flags, GDX data loading,
* and transparent handling of STRICT vs EXPLORATORY modes.
*
* Units inside optimization model:
*   Power   : MW
*   Energy  : MWh
*   Cost    : kUSD (thousand USD)
*   CO2     : tonne CO2 (= 1000 kgCO2)  [note: kgCO2/kWh * MW = tCO2/h!]
*   Time    : hour
*=======================================================================

$if not set STRATEGY        $setglobal STRATEGY 1
$if not set EXEC_MODE       $setglobal EXEC_MODE EXPLORATORY
$if not set MAP_OPT         $setglobal MAP_OPT 1
$if not set ALLOW_ASSUMED_47MAP $setglobal ALLOW_ASSUMED_47MAP 0
$if not set DIST_SCALE      $setglobal DIST_SCALE 1.0
$if not set ALPHA_TR        $setglobal ALPHA_TR 0.2
$if not set TAU_DIST        $setglobal TAU_DIST 0.8
$if not set BETA_DIST       $setglobal BETA_DIST 1.8
$if not set KAPPA_DIST      $setglobal KAPPA_DIST 350.0
$if not set GAMMA_IR        $setglobal GAMMA_IR 0.15
$if not set FLEX_NEG        $setglobal FLEX_NEG -0.6
$if not set FLEX_POS        $setglobal FLEX_POS 0.3
$if not set KAPPA_DEV       $setglobal KAPPA_DEV 1.0
$if not set CARBON_AGG_MODE $setglobal CARBON_AGG_MODE 1
$if not set PV_UNC_MODE     $setglobal PV_UNC_MODE 1
$if not set PV_COST_MID     $setglobal PV_COST_MID 205.0
$if not set ES_COST_MID     $setglobal ES_COST_MID 110.0
$if not set COST_DECAY_PV   $setglobal COST_DECAY_PV 1.0
$if not set COST_DECAY_ES   $setglobal COST_DECAY_ES 1.0
$if not set INC_BUILD_COST  $setglobal INC_BUILD_COST 1
$if not set USE_EXACT_CE    $setglobal USE_EXACT_CE 0
$if not set V_BASE_KV       $setglobal V_BASE_KV 40.0
$if not set S_BASE_MVA      $setglobal S_BASE_MVA 10.0
$if not set EPS_IN          $setglobal EPS_IN 1e-3
$if not set EPS_OUT         $setglobal EPS_OUT 1e-3
$if not set K_MAX           $setglobal K_MAX 12
$if not set S_MAX_IN        $setglobal S_MAX_IN 6
$if not set T_LIMIT         $setglobal T_LIMIT 5
$if not set S_LIMIT         $setglobal S_LIMIT 4
$if not set USE_SOCP        $setglobal USE_SOCP 1
$if not set USE_DISTFLOW    $setglobal USE_DISTFLOW 1
$if not set USE_UNC         $setglobal USE_UNC 1
$if not set USE_DDCDT       $setglobal USE_DDCDT 1
$if not set USE_ESS         $setglobal USE_ESS 1
$if not set USE_ESS_BIN     $setglobal USE_ESS_BIN 1
$if not set ESS_LOCK_HEUR   $setglobal ESS_LOCK_HEUR 0
$if not set ALG_MODE        $setglobal ALG_MODE ADM_CCP
$if not set SOLVER_LP       $setglobal SOLVER_LP highs
$if not set SOLVER_MIP      $setglobal SOLVER_MIP highs
$if not set SOLVER_QCP      $setglobal SOLVER_QCP ipopt
$if not set SOLVER_RMIQCP   $setglobal SOLVER_RMIQCP ipopt
$if not set SOLVER_MIQCP    $setglobal SOLVER_MIQCP shot
$if not set TWO_STAGE       $setglobal TWO_STAGE 1
$if not set GDXPATH         $setglobal GDXPATH data/processed/input_data.gdx
$if not set RESDIR          $setglobal RESDIR results_v2
$if not set RUN_TAG         $setglobal RUN_TAG v2_strat%STRATEGY%

Sets
  n         '47 Transportation network nodes' / n1*n47 /
  b         '69 Distribution network buses'   / b1*b69 /
  t         '5 Planning years'                / t1*t5 /
  s         '4 Representative days per year'  / s1*s4 /
  h         '24 Hourly periods per day'       / h1*h24 /
  kce_pub   'Published 3 carbon blocks'       / k1*k3 /
  kce       'Carbon pricing blocks'           / k1*k3 /
  kdist     'Detour cost piecewise blocks'    / kd1*kd8 /
  km        'Two pieces of max(.,0) Lemma 1'  / m1, m2 /
  sc_iv     'Strategy IV stochastic samples'  / sc1*sc10 /
  kpdf      'Strategy II discrete PDF points' / p1*p5 /
;
Alias (n,np,a), (b,bp), (t,tp), (h,hp);

* Active subsets for fast unit tests (TEST 11: 1 day/1 yr, TEST 12: 1 yr, TEST 13: 5 yr)
Set ta(t) 'Active planning years';
Set sa(s) 'Active representative days';
ta(t) = (ord(t) <= %T_LIMIT%);
sa(s) = (ord(s) <= %S_LIMIT%);

* Load verified inputs from GDX
Set br(b,bp)       'Directed IEEE 69-bus branches';
Set a_cand(n)      '13 candidate TN nodes (Fig. 4)';
Set b_pvess(b)     '8 EVCS-PV-ESS candidate PDN buses';
Set b_evcs_only(b) '5 EVCS-only candidate PDN buses';

Parameters
  d_tn_raw(n,np)     'Raw distance matrix (Luohu_47bus_distance_matrix.xlsx)'
  d_ch0_kw(n,h)      'Base-year expected charging demand (kW)'
  r_raw(b,bp)        'Raw branch R column from ieee69bus.xlsx (Ohm)'
  x_raw(b,bp)        'Raw branch X column from ieee69bus.xlsx (Ohm)'
  p_load_wt(b)       'Nodal active load weight (sum = 1)'
  q_load_wt(b)       'Nodal reactive load weight (sum = 1)'
  p_ieee_kw(b)       'Static IEEE 69-bus P load (kW)'
  q_ieee_kvar(b)     'Static IEEE 69-bus Q load (kVAR)'
  p_load_typ_mw(h,s) 'Typical total system active load (MW)'
  ci_mg(h)           'Grid carbon intensity (kgCO2/kWh = tCO2/MWh)'
  c_mg_mwh(h)        'Wholesale electricity price (USD/MWh)'
  c_ce_pub(kce_pub)  'Published carbon block slopes (USD/kgCO2)'
  b_ce_pub(kce_pub)  'Published carbon block intercepts (USD)'
  c_build_pub(n,t)   'Published fixed build cost (USD)'
  c_ch_pub(n,t)      'Published charger expansion cost (USD/kW)'
;
Scalar p_ieee_tot_kw, q_ieee_tot_kvar, pf_ratio_qp;

$gdxin %GDXPATH%
$load br a_cand b_pvess b_evcs_only
$load d_tn_raw d_ch0_kw r_raw x_raw p_load_wt q_load_wt
$load p_ieee_kw q_ieee_kvar p_ieee_tot_kw q_ieee_tot_kvar pf_ratio_qp
$load p_load_typ_mw ci_mg c_mg_mwh c_ce_pub b_ce_pub
$load c_build_pub c_ch_pub
$gdxin

*-----------------------------------------------------------------------
* Strategy configuration overrides
*-----------------------------------------------------------------------
Scalar
  strat_id        'Planning strategy 1..7'                / %STRATEGY% /
  use_ddcdt       '1=enable DDCDT Eq(1)-(2)'              / %USE_DDCDT% /
  use_unc         '1=enable uncertainty modeling'         / %USE_UNC% /
  use_ess         '1=enable onsite ESS'                   / %USE_ESS% /
  use_ess_bin     '1=exact binary ESS comp Eq(36)'        / %USE_ESS_BIN% /
  use_distflow    '1=enable DistFlow Eq(21)-(24)'         / %USE_DISTFLOW% /
  use_socp        '1=enable SOCP Eq(24) vs LinDF'         / %USE_SOCP% /
  inc_build_cost  '1=include Excel Build_Cost'            / %INC_BUILD_COST% /
  carbon_agg_mode '1=exact Eq(7)/(53) per-day, 2=diag'    / %CARBON_AGG_MODE% /
  pv_unc_mode     '1=BUS_DUAL exact, 2=PAPER_CLOSED_FORM' / %PV_UNC_MODE% /
  map_opt         '1=MAP_B(24->50),2=MAP_C(13->50),3=MAP_A(19/19)' / %MAP_OPT% /
  allow_47map     '1=allow ASSUMED fallback 47-site map'  / %ALLOW_ASSUMED_47MAP% /
;

* Automatic strategy flags (do not override if running targeted unit tests with explicit flags)
if (strat_id = 3,
  use_ddcdt = 0;
);
if (strat_id = 5,
  use_ess = 0;
);

* Active candidate station set A_act(n)
Set a_act(n) 'Active candidate CS nodes for current strategy';
a_act(n) = a_cand(n);
if (strat_id = 6 or strat_id = 7,
  a_act(n) = yes;
);
if (strat_id = 7,
  use_ddcdt = 0;
);

*-----------------------------------------------------------------------
* TN-PDN Coupling Mapping map_tn_pdn(n,b)
* Documents conflict between Fig. 4 caption (13->19, 24->19)
* and Fig. 4 diagram + Cap_pv_cap_ess_detailed.xlsx (includes bus 50).
*-----------------------------------------------------------------------
Set map_tn_pdn(n,b) 'Coupling map from TN candidate node n to PDN bus b';
map_tn_pdn(n,b) = no;

* 11 unambiguous pairs from Fig. 4:
map_tn_pdn('n2','b39')  = yes;
map_tn_pdn('n6','b46')  = yes;
map_tn_pdn('n8','b27')  = yes;
map_tn_pdn('n15','b15') = yes;
map_tn_pdn('n18','b31') = yes;
map_tn_pdn('n21','b10') = yes;
map_tn_pdn('n27','b23') = yes;
map_tn_pdn('n35','b57') = yes;
map_tn_pdn('n37','b35') = yes;
map_tn_pdn('n41','b5')  = yes;
map_tn_pdn('n43','b65') = yes;

* Ambiguous pair (n13, n24) vs (b19, b50):
if (map_opt = 1,
  map_tn_pdn('n13','b19') = yes;
  map_tn_pdn('n24','b50') = yes;
elseif (map_opt = 2),
  map_tn_pdn('n13','b50') = yes;
  map_tn_pdn('n24','b19') = yes;
else
  map_tn_pdn('n13','b19') = yes;
  map_tn_pdn('n24','b19') = yes;
);

* ASSUMED 47-site TN-PDN mapping for scalability Strategies VI & VII
* STRICT mode forbids fabricated mapping; requires ALLOW_ASSUMED_47MAP=1 explicitly!
Parameter tn_to_pdn_fallback(n) 'ASSUMED bus index for non-Fig4 nodes in Strategies VI/VII';
if (strat_id = 6 or strat_id = 7,
  abort$(allow_47map = 0) "BLOCKED: Actual 47-site TN-PDN mapping is MISSING from paper. Pass --ALLOW_ASSUMED_47MAP=1 only in EXPLORATORY mode.";
  loop(n$(not a_cand(n)),
    tn_to_pdn_fallback(n) = 2 + mod(ord(n)*7, 68);
  );
  loop((n,b)$(not a_cand(n) and ord(b) = tn_to_pdn_fallback(n)),
    map_tn_pdn(n,b) = yes;
  );
);

* PV-ESS eligible TN nodes: those mapped to green-dot buses (b10,b19,b23,b35,b46,b50,b57,b65)
Set a_pvess(n) 'Candidate TN nodes eligible for onsite PV and ESS';
a_pvess(n) = no;
a_pvess(n)$(a_act(n) and sum(b$(b_pvess(b) and map_tn_pdn(n,b)), 1) > 0) = yes;
* For MAP_OPT=3 (MAP_A literal 13->19, 24->19), avoid double-counting PV-ESS on bus 19:
* both stations inject charging load P_ch into bus 19, while PV/ESS sits once at n13->b19.
if (map_opt = 3,
  a_pvess('n24') = no;
);

*-----------------------------------------------------------------------
* Core Scalar Parameters (published + documented exploratory defaults)
*-----------------------------------------------------------------------
Scalars
  D_s           'Days per representative scenario'      / 90 /
  gamma_IR      'Annual interest rate'                  / %GAMMA_IR% /
  phi_ch        'Annual charging demand growth rate'    / 0.25 /
  phi_L         'Annual conventional load growth rate'  / 0.05 /
  tau_dist      'Eq (2) near-field decay param'         / %TAU_DIST% /
  beta_dist     'Eq (2) power-law exponent'             / %BETA_DIST% /
  kappa_dist    'Eq (2) far-tail exp decay param'       / %KAPPA_DIST% /
  dist_scale    'Scale factor on raw TN distance'       / %DIST_SCALE% /
  alpha_tr      'Eq (1) DDCDT transfer scaling factor'  / %ALPHA_TR% /
  kappa_dev     'Uncertainty scaling factor Table VI'   / %KAPPA_DEV% /
  flex_neg      'Eq (39) lower shift fraction'          / %FLEX_NEG% /
  flex_pos      'Eq (39) upper shift fraction'          / %FLEX_POS% /
  c_pv_curt     'PV curtailment cost (USD/kWh = kUSD/MWh)' / 0.20 /
  c_es_op       'ESS op/deg cost (USD/kWh = kUSD/MWh)'     / 0.02 /
  lam_dist_1    'Initial detour slope (USD/(km*kW))'    / 0.001 /
  lam_dist_inc  'Detour slope increment per block'      / 0.001 /
  B_dist_mw     'Detour block width (2000 km*kW = 2 km*MW)' / 2.0 /
  lam_inc       'DR shifting incentive (USD/kW = kUSD/MW)'  / 0.15 /
  b_tr_thresh_mw 'Strategy II binary threshold (500 kW = 0.5 MW)' / 0.50 /
  B_tr_mw       'Strategy II Eq (67) scale: 500*alpha_tr (MW)'    / 0.10 /
  eta_ch        'ASSUMED ESS charging efficiency'       / 0.95 /
  eta_dis       'ASSUMED ESS discharging efficiency'    / 0.95 /
  gamma_ch      'ASSUMED ESS charge C-rate (MW/MWh)'    / 0.50 /
  gamma_dis     'ASSUMED ESS discharge C-rate (MW/MWh)' / 0.50 /
  V_base_kV     'Base voltage for IEEE 69-bus (kV)'     / %V_BASE_KV% /
  S_base_MVA    'Base power for IEEE 69-bus (MVA)'      / %S_BASE_MVA% /
  V_min_pu      'ASSUMED min voltage magnitude (pu)'    / 0.90 /
  V_max_pu      'ASSUMED max voltage magnitude (pu)'    / 1.10 /
  I_max_pu      'ASSUMED max branch current (pu on 10MVA)' / 10.0 /
  P_mg_max_mw   'ASSUMED max grid active import (MW)'   / 120.0 /
  Q_mg_max_mvar 'ASSUMED max grid reactive import (MVAr)' / 100.0 /
  y_cs_max_mw   'Max cumulative charger cap per site (MW)' / 5.0 /
  dy_cs_max_mw  'Max annual charger add per site (MW)'     / 3.0 /
  y_pv_max_mw   'Max cumulative PV cap per site (MW)'      / 20.0 /
  dy_pv_max_mw  'DERIVED max annual PV add (MW, Excel)'    / 4.0 /
  y_es_max_mwh  'Max cumulative ESS cap per site (MWh)'    / 20.0 /
  dy_es_max_mwh 'DERIVED max annual ESS add (MWh, Excel)'  / 4.0 /
  eps_in        'ADM inner convergence tolerance (rel)'    / %EPS_IN% /
  eps_out       'CCP outer convergence tolerance (norm)'   / %EPS_OUT% /
  K_max         'Max outer CCP iterations'                 / %K_MAX% /
  S_max_in      'Max inner ADM iterations'                 / %S_MAX_IN% /
;

* Discount factor Eq (4): DF(t) = (1 + gamma_IR)^(1 - ord(t))
Parameter DF(t) 'Discount factor Eq (4)';
DF(t) = (1 + gamma_IR)**(1 - ord(t));

* Strategy II Eq (67): B_tr = 500 kW * alpha_tr = 0.5 MW * alpha_tr (strictly separate from 0.5 MW threshold!)
B_tr_mw = b_tr_thresh_mw * alpha_tr;

* Growth-adjusted base charging demand Eq (18) in MW
Parameters
  d_tn(n,np)        'Scaled effective distance matrix'
  d_ch0_mw(n,h,t)   'Eq (18) expected charging demand BEFORE DDCDT (MW)'
  d_ch0_tot(h,t)    'System total base charging demand at hour h, year t (MW)'
  P_load_mw(b,h,t,s)   'Eq (19) conventional active load (MW)'
  Q_load_mvar(b,h,t,s) 'Eq (20) conventional reactive load (MVAr)'
  r_pu(b,bp)        'Branch resistance in p.u. on (V_base_kV, S_base_MVA)'
  x_pu(b,bp)        'Branch reactance in p.u. on (V_base_kV, S_base_MVA)'
  Z_base_ohm        'Base impedance (Ohm)'
;
Z_base_ohm = sqr(V_base_kV) / S_base_MVA;
r_pu(br(b,bp)) = r_raw(b,bp) / Z_base_ohm;
x_pu(br(b,bp)) = x_raw(b,bp) / Z_base_ohm;

d_tn(n,np) = d_tn_raw(n,np) * dist_scale;
d_ch0_mw(n,h,t) = (d_ch0_kw(n,h) / 1000.0) * (1 + phi_ch)**(ord(t) - 1);
d_ch0_tot(h,t) = sum(n, d_ch0_mw(n,h,t));
P_load_mw(b,h,t,s) = p_load_wt(b) * p_load_typ_mw(h,s) * (1 + phi_L)**(ord(t) - 1);
Q_load_mvar(b,h,t,s) = q_load_wt(b) * (p_load_typ_mw(h,s) * pf_ratio_qp) * (1 + phi_L)**(ord(t) - 1);

*-----------------------------------------------------------------------
* Investment Cost Coefficients (in kUSD per station / MW / MWh)
* Exact published Excel values for Build_Cost & Charger cost!
* Missing exact PV/ESS draws use midpoints (205 USD/kW, 110 USD/kWh) in EXPLORATORY mode.
*-----------------------------------------------------------------------
Parameters
  c_build_kusd(n,t) 'Fixed build cost (kUSD/station)'
  c_ch_kusd(n,t)    'Charger expansion cost (kUSD/MW = USD/kW)'
  c_pv_kusd(n,t)    'PV expansion cost (kUSD/MW = USD/kW)'
  c_es_kusd(n,t)    'ESS expansion cost (kUSD/MWh = USD/kWh)'
;
* Default published costs for the 13 Fig. 4 candidates
c_build_kusd(n,t)$a_cand(n) = (c_build_pub(n,t) / 1000.0) * inc_build_cost;
c_ch_kusd(n,t)$a_cand(n)    = c_ch_pub(n,t);

* Fallback mean cost for non-Fig4 nodes in scalability Strategies VI/VII (ASSUMED)
Scalar c_build_mean, c_ch_y1_mean;
c_build_mean = sum(n$a_cand(n), c_build_pub(n,'t1')) / card(a_cand) / 1000.0;
c_ch_y1_mean = sum(n$a_cand(n), c_ch_pub(n,'t1')) / card(a_cand);
if (strat_id = 6 or strat_id = 7,
  c_build_kusd(n,t)$(not a_cand(n)) = c_build_mean * inc_build_cost;
  c_ch_kusd(n,t)$(not a_cand(n))    = c_ch_y1_mean * (0.9**(ord(t)-1));
);

c_pv_kusd(n,t) = %PV_COST_MID% * (%COST_DECAY_PV%**(ord(t)-1));
c_es_kusd(n,t) = %ES_COST_MID% * (%COST_DECAY_ES%**(ord(t)-1));

*-----------------------------------------------------------------------
* Market, Carbon & Detour Piecewise Linear Parameters (kUSD scale)
*-----------------------------------------------------------------------
Parameter c_mg_kusd(h) 'Grid electricity price (kUSD/MWh)';
c_mg_kusd(h) = c_mg_mwh(h) / 1000.0;

Parameters
  c_ce_kusd(kce) 'Carbon slope (kUSD/tCO2 = USD/kgCO2)'
  b_ce_kusd(kce) 'Carbon intercept (kUSD)'
;
c_ce_kusd(kce) = sum(kce_pub$(ord(kce_pub)=ord(kce)), c_ce_pub(kce_pub));
b_ce_kusd(kce) = sum(kce_pub$(ord(kce_pub)=ord(kce)), b_ce_pub(kce_pub)) / 1000.0;

Parameters
  lam_dist(kdist)  'Detour block slope (kUSD/(km*MW) = USD/(km*kW))'
  b_dist(kdist)    'Detour block intercept (kUSD)'
;
lam_dist(kdist) = lam_dist_1 + (ord(kdist) - 1) * lam_dist_inc;
b_dist('kd1') = 0;
loop(kdist$(ord(kdist) > 1),
  b_dist(kdist) = b_dist(kdist-1) - lam_dist_inc * (ord(kdist)-1) * B_dist_mw;
);

*-----------------------------------------------------------------------
* MISSING PV Normalized Profile (EXPLORATORY: clear-sky bell matched to Fig. 5)
* Clearly marked ASSUMED / SYNTHETIC (absent from authors' GitHub repository).
*-----------------------------------------------------------------------
Parameter lam_pv(n,h,s) 'PV capacity factor profile (0..1, SYNTHETIC - missing in repo)';
Parameter pv_shape(h)   'Clear-sky normalized solar curve';
pv_shape(h) = 0;
pv_shape(h)$(ord(h) >= 7 and ord(h) <= 18) = sin(pi * (ord(h) - 6.5) / 12.0);
Parameter scen_pv_mult(s) 'Day-type solar multiplier' / s1 0.92, s2 0.85, s3 0.96, s4 0.78 /;
lam_pv(n,h,s) = pv_shape(h) * scen_pv_mult(s);

*-----------------------------------------------------------------------
* MISSING Exact Uncertainty Arrays (EXPLORATORY: seeded deterministic draws
* strictly inside the published uniform ranges on paper p. 10!)
*   alpha_pv in [0.10, 0.18], beta_pv in [0.08, 0.15]
*   alpha_ch in [0.14, 0.23], beta_ch in [0.10, 0.17]
*-----------------------------------------------------------------------
execseed = 20260401;
Parameters
  alpha_pv(n,h,s) 'PV deviation factor [0.10, 0.18] (scaled by use_unc)'
  beta_pv(n,s)    'PV uncertainty budget [0.08, 0.15] (scaled by use_unc)'
  alpha_ch(n,h)   'Charging demand deviation [0.14, 0.23] (scaled by use_unc & kappa_dev)'
  beta_ch(h)      'Charging demand budget [0.10, 0.17] (scaled by use_unc & kappa_dev)'
;
alpha_pv(n,h,s) = use_unc * uniform(0.10, 0.18);
beta_pv(n,s)    = use_unc * uniform(0.08, 0.15);
alpha_ch(n,h)   = use_unc * kappa_dev * uniform(0.14, 0.23);
beta_ch(h)      = use_unc * kappa_dev * uniform(0.10, 0.17);

* Strategy IV stochastic realizations (Eq. 66) inside the uncertainty box
Parameter xi_ch_scen(n,h,t,sc_iv) 'Relative demand shock for Strategy IV';
xi_ch_scen(n,h,t,sc_iv) = uniform(-1, 1) * alpha_ch(n,h);

* Strategy II Appendix A discrete PDF support (Eq. 68)
Parameter d_ch_pdf_mult(kpdf) 'Relative demand multipliers for PDF support' / p1 0.80, p2 0.90, p3 1.00, p4 1.10, p5 1.20 /;
Scalar eps_mu_appA 'ASSUMED Appendix A moment tolerance (fraction of mean)' / 0.05 /;

*-----------------------------------------------------------------------
* Check STRICT mode notice
*-----------------------------------------------------------------------
$ifthenI "%EXEC_MODE%" == "STRICT"
  Display "=== STRICT MODE NOTICE ===";
  Display "The following unpublished parameters are flagged in documentation/missing_parameters.csv:";
  Display "M01 alpha_tr (47-node), M02 distance units, M03 bus 50 mapping, M04 lam_pv,";
  Display "M05 c_pv/c_es draws, M07 carbon blocks k>3, M08 uncertainty arrays, M09 Z_base.";
$endif
