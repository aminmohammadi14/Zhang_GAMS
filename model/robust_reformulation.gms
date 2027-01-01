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
