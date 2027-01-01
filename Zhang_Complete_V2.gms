*=======================================================================
* Zhang_Complete_V2.gms  (V2 Scientific Correction)
* Single self-contained integrated GAMS implementation of:
*   "Robust Renewable Charging Station Planning with Spatio-temporal
*    Flexibility and Continuous Endogenous Uncertainty"
*   Kaizhe Zhang, Yinliang Xu, Yunhan Zheng, Dingtong Yang, Wenchuan Wu,
*   and Hongbin Sun, IEEE Trans. Transp. Electrific., 2026.
*   DOI: 10.1109/TTE.2026.3699325
*
* Source data repo: ChrisZKZ/... (commit 7664d30cdc4dcf7c068a15baadd24d8ce2697363)
* Requires: data/processed/input_data.gdx
* Auto-assembled cleanly from V2 modular sources.
*=======================================================================

$title Zhang et al. (2026) IEEE TTE - Complete Integrated GAMS Model (V2)



*=======================================================================
* SECTION 1: SETS, PARAMETERS, GDX DATA LOADING & V2 MODE FLAGS
* Source module: model/sets_and_params.gms
*=======================================================================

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


*=======================================================================
* SECTION 2: DDCDT (EQ 1-2) & INVESTMENT MODEL (EQ 9-17, APP A EQ 67)
* Source module: model/ddcdt_module.gms
*=======================================================================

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


*=======================================================================
* SECTION 3: TRANSPORTATION NETWORK OPERATION (EQ 37-39)
* Source module: model/tn_operation.gms
*=======================================================================

*=======================================================================
* model/tn_operation.gms
* Transportation Network Operation Model
* Implements Equations (37), (38), (39):
*   Eq (37): sum_i P_ch(i,a,h,t) <= y_cs(a,t)
*   Eq (38): P_sh(i,h,t) = d_ch(i,h,t) - sum_a P_ch(i,a,h,t)
*   Eq (39): sum_{i,h} P_sh(i,h,t) <= 0;  flex_neg*d_ch <= P_sh <= flex_pos*d_ch
*=======================================================================

Positive Variables
  P_ch(n,a,h,t) 'Scheduled charging power from TN node n to RCS a at hour h year t (MW)'
;
Free Variables
  P_sh(n,h,t)   'Shifted charging demand at TN node n hour h year t (MW)'
;

P_ch.fx(n,a,h,t)$(not a_act(a)) = 0;

Equations
  eq_tn_cap(a,h,t)    'Eq (37) charging station capacity limit'
  eq_tn_shift(n,h,t)  'Eq (38) shifted charging demand balance'
  eq_tn_daily(t)      'Eq (39) daily charging demand satisfaction'
  eq_tn_flex_lo(n,h,t)'Eq (39) temporal flexibility lower bound'
  eq_tn_flex_hi(n,h,t)'Eq (39) temporal flexibility upper bound'
;

eq_tn_cap(a,h,t)$(a_act(a) and ta(t))..
  sum(n, P_ch(n,a,h,t)) =l= y_cs(a,t);

eq_tn_shift(n,h,t)$ta(t)..
  P_sh(n,h,t) =e= d_ch(n,h,t) - sum(a$a_act(a), P_ch(n,a,h,t));

eq_tn_daily(t)$ta(t)..
  sum((n,h), P_sh(n,h,t)) =l= 0;

eq_tn_flex_lo(n,h,t)$ta(t)..
  P_sh(n,h,t) =g= flex_neg * d_ch(n,h,t);

eq_tn_flex_hi(n,h,t)$ta(t)..
  P_sh(n,h,t) =l= flex_pos * d_ch(n,h,t);


*=======================================================================
* SECTION 4: PDN DISTFLOW SOCP, LOSSES, PV & BINARY ESS (EQ 21-36)
* Source module: model/pdn_distflow.gms
*=======================================================================

*=======================================================================
* model/pdn_distflow.gms
* Power Distribution Network Operation Model (Modified IEEE 69-Bus)
* Implements Equations (21) through (36):
*   Eq (21)-(24): DistFlow power flow & second-order cone relaxation
*   Eq (25)-(26): Nodal active & reactive power balance (coupled to TN)
*   Eq (27)-(28): Voltage & branch current limits
*   Eq (29)-(30): Substation power purchase limits
*   Eq (31)     : PV dispatch limit
*   Eq (32)-(36): ESS energy balance, power limits, cyclic SOC
*=======================================================================

Positive Variables
  P_mg(h,t,s)       'Main grid active power purchase (MW)'
  P_pv(n,h,t,s)     'Dispatched PV active power (MW)'
  P_es_ch(n,h,t,s)  'ESS charging power (MW)'
  P_es_dis(n,h,t,s) 'ESS discharging power (MW)'
  e_es(n,h,t,s)     'ESS state of energy (MWh)'
  V_sq(b,h,t,s)     'Squared nodal voltage magnitude (pu^2)'
  I_sq(b,bp,h,t,s)  'Squared branch current magnitude (pu^2)'
  P_loss(b,bp,h,t,s) 'Branch active power loss r*I_sq (MW)'
  Q_loss(b,bp,h,t,s) 'Branch reactive power loss x*I_sq (MVAr)'
;

* Eq (36) exact binary complementarity variable (no binary * capacity product!)
Binary Variables
  u_ess(n,h,t,s)    'Eq (36) 1=ESS charging, 0=ESS discharging (prevents simultaneous ch/dis)'
;

Scalar M_es_ch, M_es_dis;
M_es_ch  = gamma_ch  * y_es_max_mwh;
M_es_dis = gamma_dis * y_es_max_mwh;

Free Variables
  Q_mg(h,t,s)       'Main grid reactive power purchase (MVAr)'
  p_inj(b,h,t,s)    'Net nodal active power injection (MW)'
  q_inj(b,h,t,s)    'Net nodal reactive power injection (MVAr)'
  P_br(b,bp,h,t,s)  'Branch active power flow from b to bp (MW)'
  Q_br(b,bp,h,t,s)  'Branch reactive power flow from b to bp (MVAr)'
;

* Fix PV and ESS operational vars to 0 outside eligible nodes (or when ESS disabled)
P_pv.fx(n,h,t,s)$(not a_pvess(n)) = 0;
P_es_ch.fx(n,h,t,s)$(not a_pvess(n) or use_ess = 0)  = 0;
P_es_dis.fx(n,h,t,s)$(not a_pvess(n) or use_ess = 0) = 0;
e_es.fx(n,h,t,s)$(not a_pvess(n) or use_ess = 0)     = 0;
u_ess.fx(n,h,t,s)$(not a_pvess(n) or use_ess = 0 or use_ess_bin = 0) = 0;

* Fix substation slack voltage at 1.0 pu^2 (Eq 27)
V_sq.fx('b1',h,t,s) = 1.0;

* Voltage & current box bounds (Eq 27-28)
V_sq.lo(b,h,t,s)$(ord(b) > 1) = sqr(V_min_pu);
V_sq.up(b,h,t,s)$(ord(b) > 1) = sqr(V_max_pu);
I_sq.up(br(b,bp),h,t,s) = sqr(I_max_pu);

* Grid purchase bounds (Eq 29-30)
P_mg.up(h,t,s) = P_mg_max_mw;
Q_mg.lo(h,t,s) = -Q_mg_max_mvar;
Q_mg.up(h,t,s) =  Q_mg_max_mvar;

Equations
  eq_pdn_pinj(b,h,t,s)       'Eq (25) nodal active power injection'
  eq_pdn_qinj(b,h,t,s)       'Eq (26) nodal reactive power injection'
  eq_pdn_pflow(b,h,t,s)      'Eq (21) DistFlow active power balance'
  eq_pdn_qflow(b,h,t,s)      'Eq (22) DistFlow reactive power balance'
  eq_pdn_vdrop(b,bp,h,t,s)   'Eq (23) DistFlow voltage drop'
  eq_pdn_socp(b,bp,h,t,s)    'Eq (24) DistFlow SOCP relaxation P^2+Q^2 <= V^2*I^2'
  eq_pdn_ploss(b,bp,h,t,s)   'Branch active power loss definition (MW)'
  eq_pdn_qloss(b,bp,h,t,s)   'Branch reactive power loss definition (MVAr)'
  eq_pdn_agg_p(h,t,s)        'Fallback copper-plate active balance if use_distflow=0'
  eq_pdn_pvlim(n,h,t,s)      'Eq (31) PV dispatch limit'
  eq_ess_elim(n,h,t,s)       'Eq (32) ESS energy limit'
  eq_ess_pchim(n,h,t,s)      'Eq (33) ESS charging power limit'
  eq_ess_pdisim(n,h,t,s)     'Eq (33) ESS discharging power limit'
  eq_ess_bin_ch(n,h,t,s)     'Eq (36) ESS binary complementarity upper bound on charge'
  eq_ess_bin_dis(n,h,t,s)    'Eq (36) ESS binary complementarity upper bound on discharge'
  eq_ess_bal(n,h,t,s)        'Eq (34)-(35) ESS intertemporal cyclic balance'
;

* Nodal active power injection (MW) coupled to TN charging power via map_tn_pdn(a,b)
eq_pdn_pinj(b,h,t,s)$(ta(t) and sa(s) and use_distflow = 1)..
  p_inj(b,h,t,s) =e=
    P_mg(h,t,s)$(ord(b) = 1)
    + sum(a$(a_pvess(a) and map_tn_pdn(a,b)), P_pv(a,h,t,s) + P_es_dis(a,h,t,s) - P_es_ch(a,h,t,s))
    - P_load_mw(b,h,t,s)
    - sum((n,a)$(a_act(a) and map_tn_pdn(a,b)), P_ch(n,a,h,t));

eq_pdn_qinj(b,h,t,s)$(ta(t) and sa(s) and use_distflow = 1)..
  q_inj(b,h,t,s) =e=
    Q_mg(h,t,s)$(ord(b) = 1)
    - Q_load_mvar(b,h,t,s);

* Eq (21)-(22) in p.u. (dividing MW flows by S_base_MVA)
eq_pdn_pflow(b,h,t,s)$(ta(t) and sa(s) and use_distflow = 1)..
  p_inj(b,h,t,s) / S_base_MVA =e=
    sum(bp$br(b,bp), P_br(b,bp,h,t,s) / S_base_MVA)
    - sum(bp$br(bp,b), P_br(bp,b,h,t,s) / S_base_MVA - (r_pu(bp,b) * I_sq(bp,b,h,t,s))$(use_socp = 1));

eq_pdn_qflow(b,h,t,s)$(ta(t) and sa(s) and use_distflow = 1)..
  q_inj(b,h,t,s) / S_base_MVA =e=
    sum(bp$br(b,bp), Q_br(b,bp,h,t,s) / S_base_MVA)
    - sum(bp$br(bp,b), Q_br(bp,b,h,t,s) / S_base_MVA - (x_pu(bp,b) * I_sq(bp,b,h,t,s))$(use_socp = 1));

* Eq (23): V_j^2 = V_i^2 - 2*(r*P + x*Q) + (r^2 + x^2)*I^2
eq_pdn_vdrop(br(b,bp),h,t,s)$(ta(t) and sa(s) and use_distflow = 1)..
  V_sq(bp,h,t,s) =e=
    V_sq(b,h,t,s)
    - 2 * (r_pu(b,bp) * (P_br(b,bp,h,t,s) / S_base_MVA) + x_pu(b,bp) * (Q_br(b,bp,h,t,s) / S_base_MVA))
    + ((sqr(r_pu(b,bp)) + sqr(x_pu(b,bp))) * I_sq(b,bp,h,t,s))$(use_socp = 1);

* Eq (24): Exact convex rotated second-order cone constraint:
*   P^2 + Q^2 <= I^2 * V^2  (equivalently ||2P, 2Q, I^2 - V^2||_2 <= I^2 + V^2)
*   Note: in GAMS QCP with Gurobi, writing sqr(2P) + sqr(2Q) + sqr(I^2-V^2) <= sqr(I^2+V^2)
*   is mathematically identical to rotated SOC P_pu^2 + Q_pu^2 <= V_sq * I_sq.
eq_pdn_socp(br(b,bp),h,t,s)$(ta(t) and sa(s) and use_distflow = 1 and use_socp = 1)..
  sqr(P_br(b,bp,h,t,s) / S_base_MVA) + sqr(Q_br(b,bp,h,t,s) / S_base_MVA)
    =l= V_sq(b,h,t,s) * I_sq(b,bp,h,t,s);

* Explicit branch losses (MW and MVAr) for GDX reporting & audit
eq_pdn_ploss(br(b,bp),h,t,s)$(ta(t) and sa(s) and use_distflow = 1)..
  P_loss(b,bp,h,t,s) =e= S_base_MVA * (r_pu(b,bp) * I_sq(b,bp,h,t,s))$(use_socp = 1);

eq_pdn_qloss(br(b,bp),h,t,s)$(ta(t) and sa(s) and use_distflow = 1)..
  Q_loss(b,bp,h,t,s) =e= S_base_MVA * (x_pu(b,bp) * I_sq(b,bp,h,t,s))$(use_socp = 1);

* Copper-plate fallback (ONLY for quick debugging tests when use_distflow=0)
eq_pdn_agg_p(h,t,s)$(ta(t) and sa(s) and use_distflow = 0)..
  P_mg(h,t,s) + sum(a$a_pvess(a), P_pv(a,h,t,s) + P_es_dis(a,h,t,s) - P_es_ch(a,h,t,s))
    =e= sum(b, P_load_mw(b,h,t,s)) + sum((n,a)$a_act(a), P_ch(n,a,h,t));

* Eq (31): PV generation dispatch limit
eq_pdn_pvlim(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s))..
  P_pv(a,h,t,s) =l= lam_pv(a,h,s) * y_pv(a,t);

* Eq (32)-(36): ESS operational constraints + exact binary complementarity
eq_ess_elim(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and use_ess = 1)..
  e_es(a,h,t,s) =l= y_es(a,t);

eq_ess_pchim(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and use_ess = 1)..
  P_es_ch(a,h,t,s) =l= gamma_ch * y_es(a,t);

eq_ess_pdisim(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and use_ess = 1)..
  P_es_dis(a,h,t,s) =l= gamma_dis * y_es(a,t);

eq_ess_bin_ch(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and use_ess = 1 and use_ess_bin = 1)..
  P_es_ch(a,h,t,s) =l= M_es_ch * u_ess(a,h,t,s);

eq_ess_bin_dis(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and use_ess = 1 and use_ess_bin = 1)..
  P_es_dis(a,h,t,s) =l= M_es_dis * (1 - u_ess(a,h,t,s));

eq_ess_bal(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and use_ess = 1)..
  e_es(a,h,t,s) =e= e_es(a,h--1,t,s) + eta_ch * P_es_ch(a,h,t,s) - P_es_dis(a,h,t,s) / eta_dis;


*=======================================================================
* SECTION 5: ROBUST REFORMULATIONS (PV_UNC_MODE, LEMMA 1, EQ 62-66)
* Source module: model/robust_reformulation.gms
*=======================================================================

*=======================================================================
* model/robust_reformulation.gms
* Continuous Endogenous Uncertainty & Robust Reformulations
* Implements:
*   - Proposition 1 (Eq 50-52): Worst-case grid purchase cost under PV BUS
*     (exact scaled dual formulation pi1_y = pi1*y_pv, pi3_y = pi3*y_pv!)
*   - Proposition 2 (Eq 53-55): Blocked carbon cost under PV BUS
*     (exact scaled dual formulation omega1_y, omega3_y!)
*   - Lemma 1 (Eq 56-60): Dual LP upper approximation of worst-case DR
*     incentive cost v_inc under continuous DDU set Eq (3)
*   - Algorithm 1 Eq (62): Inner ADM dual LP subproblem (nu)
*   - Algorithm 1 Eq (63)-(65): Outer CCP DC convexification (QCP/MIQCP)
*   - Strategy IV Eq (66): Stochastic sample-average DR incentive
*=======================================================================

* Fixed dual/reference parameters updated during ADM-CCP iterations
Parameters
  nu_fix(h,t)            'Fixed dual variable nu in inner ADM step (Eq 62)'
  theta_pu_ref(n,h,t)    'Reference theta_pu for inner ADM / outer CCP'
  nu_ref(h,t)            'Reference nu for outer CCP linearization (Eq 64)'
  lam_p_ref(n,h,t)       'Reference lam_p for outer CCP linearization (Eq 64)'
  lam_m_ref(n,h,t)       'Reference lam_m for outer CCP linearization (Eq 64)'
;
nu_fix(h,t)       = 1.0;
theta_pu_ref(n,h,t) = 0.0;
nu_ref(h,t)       = 1.0;
lam_p_ref(n,h,t)  = 0.0;
lam_m_ref(n,h,t)  = 0.0;

* Variables for Proposition 1 & 2 exact scaled duals (PV uncertainty)
Positive Variables
  pi1_y(n,h,t,s)     'Prop 1 scaled dual pi1 * y_pv (kUSD-like weight)'
  pi3_y(n,t,s)       'Prop 1 scaled dual pi3 * y_pv'
  om1_y(n,h,t,s)     'Prop 2 scaled dual omega1 * y_pv'
  om3_y(n,t,s)       'Prop 2 scaled dual omega3 * y_pv'
;
pi1_y.fx(n,h,t,s)$(not a_pvess(n)) = 0;
pi3_y.fx(n,t,s)$(not a_pvess(n))   = 0;
om1_y.fx(n,h,t,s)$(not a_pvess(n)) = 0;
om3_y.fx(n,t,s)$(not a_pvess(n))   = 0;

* Variables for Lemma 1 Eq (56) (continuous DDU dual LP approx)
Positive Variables
  nu_ddu(h,t)        'Coupling dual variable nu >= 0 (Eq 56, 62)'
  lam_p(n,h,t)       'Dual variable lambda_i^+ >= 0 (Eq 56)'
  lam_m(n,h,t)       'Dual variable lambda_i^- >= 0 (Eq 56)'
  psi_ddu(n,km,h,t)  'Dual variable psi_{i,k} >= 0 (Eq 56)'
  theta_pu(n,h,t)    'Normalized DDU weight alpha_ch*d_ch / sum(d_ch0) (Eq 57)'
  p_sh_pos(n,h,t)    'Positive part (P_sh)^+ for deterministic/zero-unc check'
  p_s4_pos(n,h,t,sc_iv) 'Strategy IV positive part (P_sh + xi_ch_scen)^+ (Eq 66)'
;
Free Variables
  gam_ddu(n,h,t)     'Dual variable gamma_i (Eq 56)'
  v_mg(t,s)          'Eq (45)/(50) worst-case main grid purchase cost (kUSD/day)'
  v_inc(h,t)         'Eq (49)/(56)/(66) worst-case DR incentive cost (kUSD/hr)'
  v_dist(h,t,s)      'Eq (48) blocked detour cost (kUSD/hr)'
;

* Upper bound on nu_ddu for numerical stability
nu_ddu.up(h,t) = 100.0;

Equations
  eq_p1_dual(n,h,t,s)     'Prop 1 Eq (52) exact scaled dual constraint'
  eq_p2_dual(n,h,t,s)     'Prop 2 Eq (55) exact scaled dual constraint'
  eq_p1_vmg(t,s)          'Eq (50) worst-case grid purchase cost'
  eq_l56_theta(n,h,t)     'Eq (57) theta_pu definition'
  eq_l56_p_m1(n,h,t)      'Eq (56) lambda^+ + psi_1 >= c_1'
  eq_l56_p_m2(n,h,t)      'Eq (56) lambda^+ + psi_2 >= 0'
  eq_l56_m_m1(n,h,t)      'Eq (56) lambda^- + psi_1 + c_1 >= 0'
  eq_l56_m_m2(n,h,t)      'Eq (56) lambda^- + psi_2 >= 0'
  eq_l56_gam_m1(n,h,t)    'Eq (56) gamma >= psi_1 + P_sh'
  eq_l56_gam_m2(n,h,t)    'Eq (56) gamma >= psi_2'
  eq_l56_coup_p_adm(n,h,t)'Eq (56) coupling theta_pu*nu_fix >= lam_p (ADM primal step)'
  eq_l56_coup_m_adm(n,h,t)'Eq (56) coupling theta_pu*nu_fix >= lam_m (ADM primal step)'
  eq_l56_vinc(h,t)        'Eq (56) v_inc dual LP objective'
  eq_det_pos(n,h,t)       'Positive part P_sh^+ (zero-uncertainty mode)'
  eq_det_vinc(h,t)        'Deterministic v_inc = lam_inc * sum P_sh^+'
  eq_s4_pos(n,h,t,sc_iv)  'Eq (66) Strategy IV positive part'
  eq_s4_vinc(h,t)         'Eq (66) Strategy IV sample-average incentive cost'
  eq_adm_obj              'Eq (62) inner ADM dual objective'
  eq_adm_coup_p(n,h,t)    'Eq (62) inner ADM theta_ref*nu >= lam_p_ref'
  eq_adm_coup_m(n,h,t)    'Eq (62) inner ADM theta_ref*nu >= lam_m_ref'
  eq_ccp_qc_p(n,h,t)      'Eq (65) outer CCP convexified DC constraint for lam_p'
  eq_ccp_qc_m(n,h,t)      'Eq (65) outer CCP convexified DC constraint for lam_m'
;

*--- Proposition 1 & 2 exact scaled duals (PV uncertainty) ---
eq_p1_dual(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s))..
  pi1_y(a,h,t,s) + pi3_y(a,t,s) =g= c_mg_kusd(h) * y_pv(a,t);

eq_p2_dual(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s))..
  om1_y(a,h,t,s) + om3_y(a,t,s) =g= ci_mg(h) * y_pv(a,t);

* PV_UNC_MODE=1: BUS_DUAL exact daily budget dual (pi1_y, pi3_y)
* PV_UNC_MODE=2: PAPER_CLOSED_FORM literal Eq (50) min(alpha*c_mg, beta*c_mg)
eq_p1_vmg(t,s)$(ta(t) and sa(s))..
  v_mg(t,s) =e=
    sum(h, c_mg_kusd(h) * P_mg(h,t,s))
    + sum((a,h)$a_pvess(a),
        (alpha_pv(a,h,s) * pi1_y(a,h,t,s) + beta_pv(a,s) * pi3_y(a,t,s)) * lam_pv(a,h,s))$(pv_unc_mode = 1)
    + sum((a,h)$a_pvess(a),
        min(alpha_pv(a,h,s), beta_pv(a,s)) * c_mg_kusd(h) * lam_pv(a,h,s) * y_pv(a,t))$(pv_unc_mode = 2);

*--- Lemma 1 Eq (56) (with exact sign fix noted for lam_m: theta*nu >= lam_m) ---
eq_l56_theta(n,h,t)$ta(t)..
  theta_pu(n,h,t) =e= alpha_ch(n,h) * d_ch(n,h,t) / max(1e-6, d_ch0_tot(h,t));

eq_l56_p_m1(n,h,t)$ta(t)..
  lam_p(n,h,t) + psi_ddu(n,'m1',h,t) =g= alpha_ch(n,h) * d_ch(n,h,t);

eq_l56_p_m2(n,h,t)$ta(t)..
  lam_p(n,h,t) + psi_ddu(n,'m2',h,t) =g= 0;

eq_l56_m_m1(n,h,t)$ta(t)..
  lam_m(n,h,t) + psi_ddu(n,'m1',h,t) + alpha_ch(n,h) * d_ch(n,h,t) =g= 0;

eq_l56_m_m2(n,h,t)$ta(t)..
  lam_m(n,h,t) + psi_ddu(n,'m2',h,t) =g= 0;

eq_l56_gam_m1(n,h,t)$ta(t)..
  gam_ddu(n,h,t) =g= psi_ddu(n,'m1',h,t) + P_sh(n,h,t);

eq_l56_gam_m2(n,h,t)$ta(t)..
  gam_ddu(n,h,t) =g= psi_ddu(n,'m2',h,t);

* Inner ADM primal step: nu fixed to nu_fix(h,t)
eq_l56_coup_p_adm(n,h,t)$ta(t)..
  theta_pu(n,h,t) * nu_fix(h,t) =g= lam_p(n,h,t);

eq_l56_coup_m_adm(n,h,t)$ta(t)..
  theta_pu(n,h,t) * nu_fix(h,t) =g= lam_m(n,h,t);

eq_l56_vinc(h,t)$ta(t)..
  v_inc(h,t) =e=
    lam_inc * (nu_fix(h,t) * beta_ch(h) + sum(n, gam_ddu(n,h,t)));

* Deterministic / zero-uncertainty exact incentive
eq_det_pos(n,h,t)$ta(t)..
  p_sh_pos(n,h,t) =g= P_sh(n,h,t);

eq_det_vinc(h,t)$ta(t)..
  v_inc(h,t) =e= lam_inc * sum(n, p_sh_pos(n,h,t));

* Strategy IV Stochastic sample average Eq (66)
eq_s4_pos(n,h,t,sc_iv)$ta(t)..
  p_s4_pos(n,h,t,sc_iv) =g= P_sh(n,h,t) + xi_ch_scen(n,h,t,sc_iv) * d_ch(n,h,t);

eq_s4_vinc(h,t)$ta(t)..
  v_inc(h,t) =e= (1.0 / card(sc_iv)) * sum((n,sc_iv), lam_inc * p_s4_pos(n,h,t,sc_iv));

*--- Algorithm 1 Eq (62): Inner ADM Dual LP ---
Free Variable obj_adm;
eq_adm_obj..
  obj_adm =e= sum((h,t)$ta(t), nu_ddu(h,t) * beta_ch(h));

eq_adm_coup_p(n,h,t)$ta(t)..
  theta_pu_ref(n,h,t) * nu_ddu(h,t) =g= lam_p_ref(n,h,t);

eq_adm_coup_m(n,h,t)$ta(t)..
  theta_pu_ref(n,h,t) * nu_ddu(h,t) =g= lam_m_ref(n,h,t);

*--- Algorithm 1 Eq (63)-(65): Outer CCP DC Convexification (QCP/MIQCP) ---
* Exact DC constraint:
*   (lam + 1)^2 + (theta - nu)^2 <= (theta_ref + nu_ref)^2 + 2(theta_ref+nu_ref)(theta+nu - theta_ref-nu_ref)
*                                 + (lam_ref - 1)^2 + 2(lam_ref - 1)(lam - lam_ref)
* Note: GAMS LHS is convex quadratic, RHS is affine linear => convex QCP/MIQCP!
eq_ccp_qc_p(n,h,t)$ta(t)..
  sqr(lam_p(n,h,t) + 1) + sqr(theta_pu(n,h,t) - nu_ddu(h,t))
    =l= sqr(theta_pu_ref(n,h,t) + nu_ref(h,t))
        + 2 * (theta_pu_ref(n,h,t) + nu_ref(h,t))
            * (theta_pu(n,h,t) + nu_ddu(h,t) - theta_pu_ref(n,h,t) - nu_ref(h,t))
        + sqr(lam_p_ref(n,h,t) - 1)
        + 2 * (lam_p_ref(n,h,t) - 1) * (lam_p(n,h,t) - lam_p_ref(n,h,t));

eq_ccp_qc_m(n,h,t)$ta(t)..
  sqr(lam_m(n,h,t) + 1) + sqr(theta_pu(n,h,t) - nu_ddu(h,t))
    =l= sqr(theta_pu_ref(n,h,t) + nu_ref(h,t))
        + 2 * (theta_pu_ref(n,h,t) + nu_ref(h,t))
            * (theta_pu(n,h,t) + nu_ddu(h,t) - theta_pu_ref(n,h,t) - nu_ref(h,t))
        + sqr(lam_m_ref(n,h,t) - 1)
        + 2 * (lam_m_ref(n,h,t) - 1) * (lam_m(n,h,t) - lam_m_ref(n,h,t));

Equation eq_ccp_vinc(h,t) 'Eq (56) v_inc using variable nu_ddu in outer CCP step';
eq_ccp_vinc(h,t)$ta(t)..
  v_inc(h,t) =e=
    lam_inc * (nu_ddu(h,t) * beta_ch(h) + sum(n, gam_ddu(n,h,t)));


*=======================================================================
* SECTION 6: OBJECTIVES & COST ACCOUNTING (CORRECTED EQ 48 & EQ 7/53)
* Source module: model/objectives.gms
*=======================================================================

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


*=======================================================================
* SECTION 7: STRATEGIES I-VII & APPENDIX A (EQ 68-71 INCL. lam_0)
* Source module: model/strategy_variants.gms
*=======================================================================

*=======================================================================
* model/strategy_variants.gms
* Model definitions for ALL 7 strategies & deterministic/robust checks
*   Strategy I   : Continuous DDU + ADM-CCP (13 sites, with ESS)
*   Strategy II  : Binary DDU (500 kW threshold, Appendix A Eq 67-71)
*   Strategy III : DIU (no DDCDT, 13 sites)
*   Strategy IV  : Stochastic Eq (66) (13 sites)
*   Strategy V   : Continuous DDU without ESS (13 sites)
*   Strategy VI  : Continuous DDU (47 sites - scalability)
*   Strategy VII : DIU (47 sites - scalability)
*=======================================================================

* Strategy II Appendix A Eq (68)-(71): McCormick envelope reformulation
* for binary DDU ambiguity set with PDF support kpdf.
* Includes:
*   - Free dual variable lam_0(n,h,t) for probability normalization sum_k omega_k = 1
*   - Nonnegative duals lam_bp, lam_bm for mean moment bounds
*   - B_tr_mw = 500 kW * alpha_tr = 0.5 MW * alpha_tr (separate from 0.5 MW threshold!)
Free Variables
  lam_0(n,h,t)        'Appendix A Eq (70) dual for sum_k omega_k = 1'
;
Positive Variables
  lam_bp(n,h,t)       'Appendix A Eq (70) dual bar{lambda}^+'
  lam_bm(n,h,t)       'Appendix A Eq (70) dual bar{lambda}^-'
  u_mc1(n,a,h,t)      'Appendix A Eq (71) McCormick var u^I = lam_bp * b_cs'
  u_mc2(n,a,h,t)      'Appendix A Eq (71) McCormick var u^II = lam_bm * b_cs'
;
* Defensible valid upper bound: worst-case marginal cost wrt mean demand is lam_inc (0.15 kUSD/MW)!
Scalar M_lam_appA 'Valid upper bound on Appendix A moment duals (kUSD/MW)' / 1.0 /;
lam_bp.up(n,h,t) = M_lam_appA;
lam_bm.up(n,h,t) = M_lam_appA;

Equations
  eq_appA_dual(n,h,t,kpdf) 'Appendix A Eq (70) robust dual constraint (incl. lam_0)'
  eq_appA_vinc(h,t)        'Appendix A Eq (71) linearized objective term (incl. lam_0 & B_tr)'
  eq_appA_mc1_a(n,a,h,t)   'McCormick u_mc1 <= M * b_cs'
  eq_appA_mc1_b(n,a,h,t)   'McCormick u_mc1 <= lam_bp'
  eq_appA_mc1_c(n,a,h,t)   'McCormick u_mc1 >= lam_bp - M*(1 - b_cs)'
  eq_appA_mc2_a(n,a,h,t)   'McCormick u_mc2 <= M * b_cs'
  eq_appA_mc2_b(n,a,h,t)   'McCormick u_mc2 <= lam_bm'
  eq_appA_mc2_c(n,a,h,t)   'McCormick u_mc2 >= lam_bm - M*(1 - b_cs)'
;

eq_appA_dual(n,h,t,kpdf)$(ta(t) and strat_id = 2)..
  lam_0(n,h,t) + (lam_bp(n,h,t) - lam_bm(n,h,t)) * (d_ch_pdf_mult(kpdf) * d_ch0_mw(n,h,t))
    =g= lam_inc * (P_sh(n,h,t) + (d_ch_pdf_mult(kpdf) - 1.0) * d_ch0_mw(n,h,t));

eq_appA_vinc(h,t)$(ta(t) and strat_id = 2)..
  v_inc(h,t) =e=
    sum(n,
      lam_0(n,h,t)
      + lam_bp(n,h,t) * (1.0 + eps_mu_appA) * d_ch0_mw(n,h,t)
      - lam_bm(n,h,t) * (1.0 - eps_mu_appA) * d_ch0_mw(n,h,t)
      + B_tr_mw * sum(a$a_act(a), L_lap(n,a) * (u_mc1(n,a,h,t) - u_mc2(n,a,h,t))));

eq_appA_mc1_a(n,a,h,t)$(a_act(a) and ta(t) and strat_id = 2)..
  u_mc1(n,a,h,t) =l= M_lam_appA * b_cs(a,t);
eq_appA_mc1_b(n,a,h,t)$(a_act(a) and ta(t) and strat_id = 2)..
  u_mc1(n,a,h,t) =l= lam_bp(n,h,t);
eq_appA_mc1_c(n,a,h,t)$(a_act(a) and ta(t) and strat_id = 2)..
  u_mc1(n,a,h,t) =g= lam_bp(n,h,t) - M_lam_appA * (1 - b_cs(a,t));

eq_appA_mc2_a(n,a,h,t)$(a_act(a) and ta(t) and strat_id = 2)..
  u_mc2(n,a,h,t) =l= M_lam_appA * b_cs(a,t);
eq_appA_mc2_b(n,a,h,t)$(a_act(a) and ta(t) and strat_id = 2)..
  u_mc2(n,a,h,t) =l= lam_bm(n,h,t);
eq_appA_mc2_c(n,a,h,t)$(a_act(a) and ta(t) and strat_id = 2)..
  u_mc2(n,a,h,t) =g= lam_bm(n,h,t) - M_lam_appA * (1 - b_cs(a,t));

*--- Model Assemblies (V2: includes eq_sum_vdist, eq_ess_bin_ch/dis, eq_pdn_ploss/qloss) ---

* 1. Common core equations
Model m_core /
  eq_obj_total, eq_cost_inv, eq_epi_pdn, eq_ce_daily, eq_ce_blk, eq_epi_ce,
  eq_epi_vdist, eq_sum_vdist, eq_epi_tn,
  eq_ddcdt_demand,
  eq_inv_z_mono, eq_inv_z_link, eq_inv_ycs_up, eq_inv_dycs_link, eq_inv_dycs_up,
  eq_inv_ypv_up, eq_inv_dypv_link, eq_inv_dypv_up,
  eq_inv_yes_up, eq_inv_dyes_link, eq_inv_dyes_up,
  eq_tn_cap, eq_tn_shift, eq_tn_daily, eq_tn_flex_lo, eq_tn_flex_hi,
  eq_pdn_pinj, eq_pdn_qinj, eq_pdn_pflow, eq_pdn_qflow, eq_pdn_vdrop, eq_pdn_socp,
  eq_pdn_ploss, eq_pdn_qloss,
  eq_pdn_agg_p, eq_pdn_pvlim,
  eq_ess_elim, eq_ess_pchim, eq_ess_pdisim, eq_ess_bin_ch, eq_ess_bin_dis, eq_ess_bal,
  eq_p1_dual, eq_p2_dual, eq_p1_vmg
/;

* 2. ADM inner primal block (relaxed Eq 42 with Eq 56 and fixed nu_fix)
Model m_adm_primal /
  m_core,
  eq_l56_theta, eq_l56_p_m1, eq_l56_p_m2, eq_l56_m_m1, eq_l56_m_m2,
  eq_l56_gam_m1, eq_l56_gam_m2,
  eq_l56_coup_p_adm, eq_l56_coup_m_adm, eq_l56_vinc
/;

* 3. ADM inner dual block (Eq 62)
Model m_adm_dual /
  eq_adm_obj, eq_adm_coup_p, eq_adm_coup_m
/;

* 4. CCP outer convexified block (relaxed Eq 42 with Eq 65 QC)
Model m_ccp_outer /
  m_core,
  eq_l56_theta, eq_l56_p_m1, eq_l56_p_m2, eq_l56_m_m1, eq_l56_m_m2,
  eq_l56_gam_m1, eq_l56_gam_m2,
  eq_ccp_qc_p, eq_ccp_qc_m, eq_ccp_vinc
/;

* 5. Zero-uncertainty / Deterministic check model
Model m_det /
  m_core, eq_det_pos, eq_det_vinc
/;

* 6. Strategy IV Stochastic model (Eq 66)
Model m_strat4 /
  m_core, eq_s4_pos, eq_s4_vinc
/;

* 7. Strategy II Binary DDU (Appendix A Eq 67-71)
Model m_strat2 /
  m_core,
  eq_appA_bcs_lo, eq_appA_bcs_hi,
  eq_appA_dual, eq_appA_vinc,
  eq_appA_mc1_a, eq_appA_mc1_b, eq_appA_mc1_c,
  eq_appA_mc2_a, eq_appA_mc2_b, eq_appA_mc2_c
/;

* 8. Linearized (LinDistFlow) MIP versions for Stage-1 binary siting warm-start
*    (Includes exact eq_sum_vdist, eq_ess_bin_ch/dis, eq_pdn_ploss/qloss!)
Model m_det_mip /
  eq_obj_total, eq_cost_inv, eq_epi_pdn, eq_ce_daily, eq_ce_blk, eq_epi_ce,
  eq_epi_vdist, eq_sum_vdist, eq_epi_tn, eq_ddcdt_demand,
  eq_inv_z_mono, eq_inv_z_link, eq_inv_ycs_up, eq_inv_dycs_link, eq_inv_dycs_up,
  eq_inv_ypv_up, eq_inv_dypv_link, eq_inv_dypv_up,
  eq_inv_yes_up, eq_inv_dyes_link, eq_inv_dyes_up,
  eq_tn_cap, eq_tn_shift, eq_tn_daily, eq_tn_flex_lo, eq_tn_flex_hi,
  eq_pdn_pinj, eq_pdn_qinj, eq_pdn_pflow, eq_pdn_qflow, eq_pdn_vdrop,
  eq_pdn_ploss, eq_pdn_qloss,
  eq_pdn_agg_p, eq_pdn_pvlim, eq_ess_elim, eq_ess_pchim, eq_ess_pdisim,
  eq_ess_bin_ch, eq_ess_bin_dis, eq_ess_bal,
  eq_p1_dual, eq_p2_dual, eq_p1_vmg, eq_det_pos, eq_det_vinc
/;

Model m_adm_primal_mip /
  eq_obj_total, eq_cost_inv, eq_epi_pdn, eq_ce_daily, eq_ce_blk, eq_epi_ce,
  eq_epi_vdist, eq_sum_vdist, eq_epi_tn, eq_ddcdt_demand,
  eq_inv_z_mono, eq_inv_z_link, eq_inv_ycs_up, eq_inv_dycs_link, eq_inv_dycs_up,
  eq_inv_ypv_up, eq_inv_dypv_link, eq_inv_dypv_up,
  eq_inv_yes_up, eq_inv_dyes_link, eq_inv_dyes_up,
  eq_tn_cap, eq_tn_shift, eq_tn_daily, eq_tn_flex_lo, eq_tn_flex_hi,
  eq_pdn_pinj, eq_pdn_qinj, eq_pdn_pflow, eq_pdn_qflow, eq_pdn_vdrop,
  eq_pdn_ploss, eq_pdn_qloss,
  eq_pdn_agg_p, eq_pdn_pvlim, eq_ess_elim, eq_ess_pchim, eq_ess_pdisim,
  eq_ess_bin_ch, eq_ess_bin_dis, eq_ess_bal,
  eq_p1_dual, eq_p2_dual, eq_p1_vmg,
  eq_l56_theta, eq_l56_p_m1, eq_l56_p_m2, eq_l56_m_m1, eq_l56_m_m2,
  eq_l56_gam_m1, eq_l56_gam_m2,
  eq_l56_coup_p_adm, eq_l56_coup_m_adm, eq_l56_vinc
/;

Model m_strat4_mip /
  eq_obj_total, eq_cost_inv, eq_epi_pdn, eq_ce_daily, eq_ce_blk, eq_epi_ce,
  eq_epi_vdist, eq_sum_vdist, eq_epi_tn, eq_ddcdt_demand,
  eq_inv_z_mono, eq_inv_z_link, eq_inv_ycs_up, eq_inv_dycs_link, eq_inv_dycs_up,
  eq_inv_ypv_up, eq_inv_dypv_link, eq_inv_dypv_up,
  eq_inv_yes_up, eq_inv_dyes_link, eq_inv_dyes_up,
  eq_tn_cap, eq_tn_shift, eq_tn_daily, eq_tn_flex_lo, eq_tn_flex_hi,
  eq_pdn_pinj, eq_pdn_qinj, eq_pdn_pflow, eq_pdn_qflow, eq_pdn_vdrop,
  eq_pdn_ploss, eq_pdn_qloss,
  eq_pdn_agg_p, eq_pdn_pvlim, eq_ess_elim, eq_ess_pchim, eq_ess_pdisim,
  eq_ess_bin_ch, eq_ess_bin_dis, eq_ess_bal,
  eq_p1_dual, eq_p2_dual, eq_p1_vmg, eq_s4_pos, eq_s4_vinc
/;

Model m_strat2_mip /
  eq_obj_total, eq_cost_inv, eq_epi_pdn, eq_ce_daily, eq_ce_blk, eq_epi_ce,
  eq_epi_vdist, eq_sum_vdist, eq_epi_tn, eq_ddcdt_demand,
  eq_inv_z_mono, eq_inv_z_link, eq_inv_ycs_up, eq_inv_dycs_link, eq_inv_dycs_up,
  eq_inv_ypv_up, eq_inv_dypv_link, eq_inv_dypv_up,
  eq_inv_yes_up, eq_inv_dyes_link, eq_inv_dyes_up,
  eq_tn_cap, eq_tn_shift, eq_tn_daily, eq_tn_flex_lo, eq_tn_flex_hi,
  eq_pdn_pinj, eq_pdn_qinj, eq_pdn_pflow, eq_pdn_qflow, eq_pdn_vdrop,
  eq_pdn_ploss, eq_pdn_qloss,
  eq_pdn_agg_p, eq_pdn_pvlim, eq_ess_elim, eq_ess_pchim, eq_ess_pdisim,
  eq_ess_bin_ch, eq_ess_bin_dis, eq_ess_bal,
  eq_p1_dual, eq_p2_dual, eq_p1_vmg,
  eq_appA_bcs_lo, eq_appA_bcs_hi,
  eq_appA_dual, eq_appA_vinc,
  eq_appA_mc1_a, eq_appA_mc1_b, eq_appA_mc1_c,
  eq_appA_mc2_a, eq_appA_mc2_b, eq_appA_mc2_c
/;


*=======================================================================
* SECTION 8+: SOLVE DISPATCH, HONEST DIAGNOSTICS & GDX UNLOAD
*=======================================================================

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

*=======================================================================
* SECTION 8: ALGORITHM 1 - COMBINED ADM-CCP (V2 STRICT GATING)
* Source module: algorithms/adm_ccp.gms
*=======================================================================

*=======================================================================
* algorithms/adm_ccp.gms  (V2 Scientific Correction)
* Implements Algorithm 1: Combined ADM-CCP Algorithm
*   Outer loop k = 0..K_max:
*     Inner ADM loop s = 1..S_max_in:
*       Step 2: Solve Eq (62) dual LP with valid primal block -> nu_fix
*       Step 3: Solve relaxed Eq (42) with fixed nu_fix -> Theta_prim
*       Step 4: Strict feasibility check + convergence metrics
*     Outer CCP Step (3): Solve relaxed Eq (42) with QC Eq (65) -> x_hat
*     Strict status check: NEVER accept infeasible iterate or update ref!
*     Track: obj change, d_nu, d_theta, d_lam, bilinear residual, CCP residual
*=======================================================================

Set k_out 'Outer CCP iteration index' / ko0*ko20 /;
Set s_in  'Inner ADM iteration index' / si0*si20 /;

Parameters
  hist_V(k_out,s_in)       'Objective value V (kUSD)'
  hist_rel_diff(k_out,s_in)'Relative objective change'
  hist_norm_diff(k_out)    'Outer step norm'
  hist_time_s(k_out,s_in)  'Cumulative wall time (s)'
  hist_mstat(k_out,s_in)   'Model status code'
  hist_sstat(k_out,s_in)   'Solver status code'
  hist_V_outer(k_out)      'Outer CCP objective value (kUSD)'
  nu_prev(h,t)             'Previous nu iterate'
  theta_prev(n,h,t)        'Previous theta_pu iterate'
  lam_p_prev(n,h,t)        'Previous lam_p iterate'
  lam_m_prev(n,h,t)        'Previous lam_m iterate'
;

Scalars
  t_start_wall   'Start wall time'
  v_prev         'Previous accepted objective (kUSD)'
  v_curr         'Current objective (kUSD)'
  rel_gap_in     'Inner relative obj change'
  d_nu_norm      'Change in nu (L2)'
  d_theta_norm   'Change in theta_pu (L2)'
  d_lam_norm     'Change in lam_p/lam_m (L2)'
  bilin_res_max  'Max violation max(0, lam - theta*nu) across (n,h,t)'
  ccp_res_max    'Max outer CCP residual'
  norm_gap_out   'Combined outer step norm'
  converged_in   '1 iff inner ADM converged strictly'
  converged_out  '1 iff outer CCP converged strictly'
  dual_ok        '1 iff Eq (62) dual solve returned valid status'
  primal_ok      '1 iff primal solve returned valid status'
  ccp_step_ok    '1 iff outer CCP solve returned valid status'
  adm_fail_flag  '1 if any step failed / aborted'
  k_used         'Outer iterations executed'
  s_used         'Inner iterations executed'
  adm_ok         '1 if ADM inner loop active'
  ccp_ok         '1 if CCP outer step active'
  last_mstat     'Last accepted model status'
  last_sstat     'Last accepted solver status'
  last_objest    'Last solver best bound'
  last_numequ    'Last model num equations'
  last_numvar    'Last model num variables'
  last_numbin    'Last model num binary vars'
  z_fixed_once   '1 once Stage-1 binary siting is solved in TWO_STAGE mode'
  stop_code      '1=CONVERGED_ADM_CCP, 2=CONVERGED_ADM_ONLY, 3=MAX_ITER, 4=INFEAS_OR_FAIL, 5=DUAL_FAIL'
;

last_mstat = 0; last_sstat = 0; last_objest = 0;
last_numequ = 0; last_numvar = 0; last_numbin = 0;
z_fixed_once = 0; adm_fail_flag = 0; stop_code = 3;
d_nu_norm = 0; d_theta_norm = 0; d_lam_norm = 0;
bilin_res_max = 0; ccp_res_max = 0;

adm_ok = 1;
ccp_ok = 1;
$ifI "%ALG_MODE%" == "ADM_ONLY" ccp_ok = 0;
$ifI "%ALG_MODE%" == "CCP_ONLY" adm_ok = 0;

* Initialize reference point from zero-transfer base demand
nu_fix(h,t)         = 1.0;
nu_ref(h,t)         = 1.0;
theta_pu_ref(n,h,t) = alpha_ch(n,h) * d_ch0_mw(n,h,t) / max(1e-6, d_ch0_tot(h,t));
lam_p_ref(n,h,t)    = 0.0;
lam_m_ref(n,h,t)    = 0.0;

File fconv / "%RESDIR%/convergence_history_%RUN_TAG%.csv" /;
put fconv;
put "run_tag,alg_mode,outer_k,inner_s,phase,obj_kusd,inv_kusd,pdn_kusd,ce_kusd,tn_kusd,rel_diff,d_nu,d_theta,d_lam,bilin_res_max,norm_diff,model_stat,solver_stat,accepted,elapsed_s" /;
putclose fconv;
fconv.ap = 1;

option optcr   = 0.01;
option reslim  = 300;
option threads = 4;
option lp      = %SOLVER_LP%;
option mip     = %SOLVER_MIP%;
option qcp     = %SOLVER_QCP%;
option rmiqcp  = %SOLVER_RMIQCP%;
option miqcp   = %SOLVER_MIQCP%;

t_start_wall = jnow;
converged_out = 0;
v_prev = 1e20;
k_used = 0;

* Stage-1 MIP (ONLY when TWO_STAGE=1) optimizes binary siting z_cs, dz_cs, and ESS u_ess!
* If ESS_LOCK_HEUR=1: first relax u_ess (130 siting binaries -> fast!), then lock
* u_ess = 1{P_es_ch >= P_es_dis} and re-solve with EXACT Eq (36) complementarity!
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
$ifthenE (%ESS_LOCK_HEUR%=1)
  u_ess.lo(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)) = 0;
  u_ess.up(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)) = 1;
  m_adm_primal_mip.optfile = 1;
  solve m_adm_primal_mip using rmip minimizing V_obj;
  if (m_adm_primal_mip.modelstat = 1 or m_adm_primal_mip.modelstat = 2 or m_adm_primal_mip.modelstat = 7,
    u_ess.fx(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)) = 0;
    u_ess.fx(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s) and (P_es_ch.l(a,h,t,s) > P_es_dis.l(a,h,t,s))) = 1;
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = 1$(y_cs.l(n,t) > 1e-4);
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = z_cs.l(n,t) - z_cs.l(n,t-1)$(ord(t) > 1);
  );
$endif
  m_adm_primal_mip.optfile = 1;
  solve m_adm_primal_mip using mip minimizing V_obj;
  last_mstat  = m_adm_primal_mip.modelstat;
  last_sstat  = m_adm_primal_mip.solvestat;
  last_objest = m_adm_primal_mip.objest;
  last_numequ = m_adm_primal_mip.numequ;
  last_numvar = m_adm_primal_mip.numvar;
  last_numbin = m_adm_primal_mip.numdvar;

  if (m_adm_primal_mip.modelstat = 1 or m_adm_primal_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    if (use_ess = 1 and use_ess_bin = 1,
      u_ess.fx(a,h,t,s)$(a_pvess(a) and ta(t) and sa(s)) = round(u_ess.l(a,h,t,s));
    );
    z_fixed_once = 1;
    use_socp = %USE_SOCP%;
    put fconv;
    put "%RUN_TAG%,%ALG_MODE%,0,0,STAGE1_MIP,"
        V_obj.l:0:4 ","
        (sum(t$ta(t), DF(t)*C_inv.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_pdn.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_ce.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_tn.l(t))):0:4 ",0,0,0,0,0,0,"
        m_adm_primal_mip.modelstat:0:0 "," m_adm_primal_mip.solvestat:0:0 ",1,"
        ((jnow - t_start_wall)*86400):0:2 /;
    putclose fconv;
  else
    adm_fail_flag = 1;
    stop_code = 4;
    Display "FATAL: Stage-1 MIP failed to return a valid feasible/optimal solution!";
  );
$endif

loop(k_out$(ord(k_out) <= K_max + 1 and converged_out = 0 and adm_fail_flag = 0),
  k_used = ord(k_out) - 1;
  converged_in = 0;
  s_used = 0;

  if (adm_ok = 1,
    loop(s_in$(ord(s_in) <= S_max_in and converged_in = 0 and adm_fail_flag = 0),
      s_used = ord(s_in);
      nu_prev(h,t)$ta(t)      = nu_fix(h,t);
      theta_prev(n,h,t)$ta(t) = theta_pu_ref(n,h,t);
      lam_p_prev(n,h,t)$ta(t) = lam_p_ref(n,h,t);
      lam_m_prev(n,h,t)$ta(t) = lam_m_ref(n,h,t);

*     Step 2: Solve inner dual LP Eq (62) with previous primal block
      dual_ok = 1;
      if (ord(k_out) > 1 or ord(s_in) > 1,
        solve m_adm_dual using lp minimizing obj_adm;
        if (m_adm_dual.modelstat = 1 or m_adm_dual.modelstat = 2,
          nu_fix(h,t)$ta(t) = max(0, nu_ddu.l(h,t));
        else
          dual_ok = 0;
          adm_fail_flag = 1;
          stop_code = 5;
          Display "ABORT: Eq (62) dual LP failed! Do NOT reuse stale nu_fix.";
          put fconv;
          put "%RUN_TAG%,%ALG_MODE%," (ord(k_out)-1):0:0 "," (ord(s_in)):0:0 ",ADM_DUAL_FAIL,0,0,0,0,0,0,0,0,0,0,0,"
              m_adm_dual.modelstat:0:0 "," m_adm_dual.solvestat:0:0 ",0,"
              ((jnow - t_start_wall)*86400):0:2 /;
          putclose fconv;
        );
      );

*     Step 3: Solve relaxed Eq (42) with fixed nu_fix
      if (dual_ok = 1,
        primal_ok = 0;
$ifthenE (%TWO_STAGE%=1)
$ifthenE (%USE_SOCP%=1)
        m_adm_primal.optfile = 1;
        solve m_adm_primal using rmiqcp minimizing V_obj;
        last_mstat  = m_adm_primal.modelstat;
        last_sstat  = m_adm_primal.solvestat;
        last_objest = m_adm_primal.objest;
        last_numequ = m_adm_primal.numequ;
        last_numvar = m_adm_primal.numvar;
        last_numbin = m_adm_primal.numdvar;
        if (last_mstat = 1 or last_mstat = 2 or last_mstat = 7, primal_ok = 1);
$else
        solve m_adm_primal_mip using rmip minimizing V_obj;
        last_mstat  = m_adm_primal_mip.modelstat;
        last_sstat  = m_adm_primal_mip.solvestat;
        last_objest = m_adm_primal_mip.objest;
        last_numequ = m_adm_primal_mip.numequ;
        last_numvar = m_adm_primal_mip.numvar;
        last_numbin = m_adm_primal_mip.numdvar;
        if (last_mstat = 1 or last_mstat = 2, primal_ok = 1);
$endif
$else
        solve m_adm_primal using miqcp minimizing V_obj;
        last_mstat  = m_adm_primal.modelstat;
        last_sstat  = m_adm_primal.solvestat;
        last_objest = m_adm_primal.objest;
        last_numequ = m_adm_primal.numequ;
        last_numvar = m_adm_primal.numvar;
        last_numbin = m_adm_primal.numdvar;
        if (last_mstat = 1 or last_mstat = 2 or last_mstat = 8, primal_ok = 1);
$endif

        if (primal_ok = 1,
          v_curr = V_obj.l;
          rel_gap_in   = abs(v_curr - v_prev) / max(1.0, abs(v_curr));
          d_nu_norm    = sqrt(sum((h,t)$ta(t), sqr(nu_fix(h,t) - nu_prev(h,t))));
          d_theta_norm = sqrt(sum((n,h,t)$ta(t), sqr(theta_pu.l(n,h,t) - theta_prev(n,h,t))));
          d_lam_norm   = sqrt(sum((n,h,t)$ta(t), sqr(lam_p.l(n,h,t) - lam_p_prev(n,h,t)) + sqr(lam_m.l(n,h,t) - lam_m_prev(n,h,t))));
          bilin_res_max = smax((n,h,t)$ta(t), max(0, max(lam_p.l(n,h,t), lam_m.l(n,h,t)) - theta_pu.l(n,h,t)*nu_fix(h,t)));

          put fconv;
          put "%RUN_TAG%,%ALG_MODE%," (ord(k_out)-1):0:0 "," (ord(s_in)):0:0 ",ADM_PRIMAL,"
              V_obj.l:0:4 ","
              (sum(t$ta(t), DF(t)*C_inv.l(t))):0:4 ","
              (sum(t$ta(t), DF(t)*V_pdn.l(t))):0:4 ","
              (sum(t$ta(t), DF(t)*V_ce.l(t))):0:4 ","
              (sum(t$ta(t), DF(t)*V_tn.l(t))):0:4 ","
              rel_gap_in:0:6 "," d_nu_norm:0:6 "," d_theta_norm:0:6 "," d_lam_norm:0:6 ","
              bilin_res_max:0:8 ",0,"
              last_mstat:0:0 "," last_sstat:0:0 ",1,"
              ((jnow - t_start_wall)*86400):0:2 /;
          putclose fconv;

*         Accept valid iterate as new reference
          theta_pu_ref(n,h,t)$ta(t) = theta_pu.l(n,h,t);
          lam_p_ref(n,h,t)$ta(t)    = lam_p.l(n,h,t);
          lam_m_ref(n,h,t)$ta(t)    = lam_m.l(n,h,t);
          nu_ref(h,t)$ta(t)         = nu_fix(h,t);
          v_prev = v_curr;

*         Strict inner convergence requires BOTH objective AND variable changes small!
          if (ord(s_in) > 1 and rel_gap_in < eps_in and d_nu_norm < 1e-2 and d_theta_norm < 1e-3,
            converged_in = 1;
          );
        else
          adm_fail_flag = 1;
          stop_code = 4;
          put fconv;
          put "%RUN_TAG%,%ALG_MODE%," (ord(k_out)-1):0:0 "," (ord(s_in)):0:0 ",ADM_PRIMAL_FAIL,"
              V_obj.l:0:4 ",0,0,0,0,0,0,0,0,0,0,"
              last_mstat:0:0 "," last_sstat:0:0 ",0,"
              ((jnow - t_start_wall)*86400):0:2 /;
          putclose fconv;
        );
      );
    );
  );

* Outer Step (3): CCP convexified QC problem Eq (65)
  if (ccp_ok = 1 and adm_fail_flag = 0,
    nu_ddu.l(h,t)$ta(t) = nu_ref(h,t);
    m_ccp_outer.optfile = 1;
    ccp_step_ok = 0;
$ifthenE (%TWO_STAGE%=1)
    solve m_ccp_outer using rmiqcp minimizing V_obj;
    if (m_ccp_outer.modelstat = 1 or m_ccp_outer.modelstat = 2, ccp_step_ok = 1);
$else
    solve m_ccp_outer using miqcp minimizing V_obj;
    if (m_ccp_outer.modelstat = 1 or m_ccp_outer.modelstat = 2 or m_ccp_outer.modelstat = 8, ccp_step_ok = 1);
$endif
    last_mstat  = m_ccp_outer.modelstat;
    last_sstat  = m_ccp_outer.solvestat;
    last_objest = m_ccp_outer.objest;
    last_numequ = m_ccp_outer.numequ;
    last_numvar = m_ccp_outer.numvar;
    last_numbin = m_ccp_outer.numdvar;

    if (ccp_step_ok = 1,
      d_nu_norm    = sqrt(sum((h,t)$ta(t), sqr(nu_ddu.l(h,t) - nu_ref(h,t))));
      d_theta_norm = sqrt(sum((n,h,t)$ta(t), sqr(theta_pu.l(n,h,t) - theta_pu_ref(n,h,t))));
      d_lam_norm   = sqrt(sum((n,h,t)$ta(t), sqr(lam_p.l(n,h,t) - lam_p_ref(n,h,t)) + sqr(lam_m.l(n,h,t) - lam_m_ref(n,h,t))));
      bilin_res_max = smax((n,h,t)$ta(t), max(0, max(lam_p.l(n,h,t), lam_m.l(n,h,t)) - theta_pu.l(n,h,t)*nu_ddu.l(h,t)));
      norm_gap_out = sqrt(sqr(d_nu_norm) + sqr(d_theta_norm) + sqr(d_lam_norm));

      put fconv;
      put "%RUN_TAG%,%ALG_MODE%," (ord(k_out)-1):0:0 "," s_used:0:0 ",CCP_OUTER,"
          V_obj.l:0:4 ","
          (sum(t$ta(t), DF(t)*C_inv.l(t))):0:4 ","
          (sum(t$ta(t), DF(t)*V_pdn.l(t))):0:4 ","
          (sum(t$ta(t), DF(t)*V_ce.l(t))):0:4 ","
          (sum(t$ta(t), DF(t)*V_tn.l(t))):0:4 ","
          (abs(V_obj.l - v_prev)/max(1.0, abs(V_obj.l))):0:6 ","
          d_nu_norm:0:6 "," d_theta_norm:0:6 "," d_lam_norm:0:6 ","
          bilin_res_max:0:8 "," norm_gap_out:0:6 ","
          last_mstat:0:0 "," last_sstat:0:0 ",1,"
          ((jnow - t_start_wall)*86400):0:2 /;
      putclose fconv;

      nu_ref(h,t)$ta(t)         = max(0, nu_ddu.l(h,t));
      nu_fix(h,t)$ta(t)         = max(0, nu_ddu.l(h,t));
      theta_pu_ref(n,h,t)$ta(t) = theta_pu.l(n,h,t);
      lam_p_ref(n,h,t)$ta(t)    = lam_p.l(n,h,t);
      lam_m_ref(n,h,t)$ta(t)    = lam_m.l(n,h,t);
      v_prev = V_obj.l;

      if (norm_gap_out < eps_out and bilin_res_max < 1e-4,
        converged_out = 1;
        stop_code = 1;
      );
    else
*     CRITICAL: DO NOT accept infeasible CCP iterate or overwrite reference!
      adm_fail_flag = 1;
      stop_code = 4;
      put fconv;
      put "%RUN_TAG%,%ALG_MODE%," (ord(k_out)-1):0:0 "," s_used:0:0 ",CCP_OUTER_REJECTED,"
          V_obj.l:0:4 ",0,0,0,0,0,0,0,0,0,0,"
          last_mstat:0:0 "," last_sstat:0:0 ",0,"
          ((jnow - t_start_wall)*86400):0:2 /;
      putclose fconv;
      Display "REJECTED: Outer CCP returned non-optimal/infeasible status; NOT updating reference point.";
    );
  elseif (ccp_ok = 0 and adm_fail_flag = 0),
    converged_out = 1;
    stop_code = 2;
  );
);

Scalar total_elapsed_s;
total_elapsed_s = (jnow - t_start_wall) * 86400;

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
