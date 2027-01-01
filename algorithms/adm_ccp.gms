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
