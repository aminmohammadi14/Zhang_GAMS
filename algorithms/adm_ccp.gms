*=======================================================================
* algorithms/adm_ccp.gms
* Implements Algorithm 1: Combined ADM-CCP Algorithm
*   Outer loop k = 0..K_max:
*     Inner ADM loop s = 1..S_max_in:
*       Step 2: Solve Eq (62) with theta_pu_ref, lam_p_ref, lam_m_ref -> nu_fix
*       Step 3: Solve relaxed Eq (42) with fixed nu_fix -> Theta_prim
*       Step 4: Record obj history, check |V(s) - V(s-1)| / |V(s)| < eps_in
*     Outer CCP Step (3): Solve relaxed Eq (42) with QC Eq (65) -> x_hat
*     Check ||x_tilde - x_hat|| < eps_out; else update reference point
*
* Supports ALG_MODE: ADM_CCP (default), ADM_ONLY, CCP_ONLY
* Logs full iteration history to results/convergence_history_%RUN_TAG%.csv
* and GDX results/res_%RUN_TAG%.gdx
*=======================================================================

Set k_out 'Outer CCP iteration index' / ko0*ko20 /;
Set s_in  'Inner ADM iteration index' / si0*si20 /;

Parameters
  hist_V(k_out,s_in)     'Objective value V (kUSD)'
  hist_rel_diff(k_out,s_in) 'Relative obj change'
  hist_norm_diff(k_out)  'Outer ||x_tilde - x_hat|| norm'
  hist_time_s(k_out,s_in)'Cumulative wall time (s)'
  hist_mstat(k_out,s_in) 'Model status code'
  hist_sstat(k_out,s_in) 'Solver status code'
  hist_V_outer(k_out)    'Outer CCP objective value (kUSD)'
;

Scalars
  t_start_wall   'Start wall time'
  v_prev         'Previous objective (kUSD)'
  v_curr         'Current objective (kUSD)'
  rel_gap_in     'Inner relative gap'
  norm_gap_out   'Outer step norm'
  converged_in   'Inner convergence flag'
  converged_out  'Outer convergence flag'
  k_used         'Outer iterations executed'
  s_used         'Inner iterations executed'
  adm_ok         '1 if ADM inner loop active'
  ccp_ok         '1 if CCP outer step active'
  last_mstat     'Last solved model status'
  last_sstat     'Last solved solver status'
  z_fixed_once   '1 once Stage-1 binary siting is solved in TWO_STAGE mode'
;
last_mstat = 0; last_sstat = 0; z_fixed_once = 0;

adm_ok = 1;
ccp_ok = 1;
$ifI "%ALG_MODE%" == "ADM_ONLY" ccp_ok = 0;
$ifI "%ALG_MODE%" == "CCP_ONLY" adm_ok = 0;

* Initialize reference point (nu_fix = 1.0, theta_pu_ref = alpha_ch*d_ch0/d_ch0_tot)
nu_fix(h,t)         = 1.0;
nu_ref(h,t)         = 1.0;
theta_pu_ref(n,h,t) = alpha_ch(n,h) * d_ch0_mw(n,h,t) / max(1e-6, d_ch0_tot(h,t));
lam_p_ref(n,h,t)    = 0.0;
lam_m_ref(n,h,t)    = 0.0;

File fconv / "%RESDIR%/convergence_history_%RUN_TAG%.csv" /;
put fconv;
put "run_tag,alg_mode,outer_k,inner_s,phase,obj_kusd,inv_kusd,pdn_kusd,ce_kusd,tn_kusd,rel_diff,norm_diff,model_stat,solver_stat,elapsed_s" /;
putclose fconv;
fconv.ap = 1;

option optcr = 0.005;
option reslim = 600;
option threads = 4;

* Use configured solvers (default HIGHS for LP/MIP, IPOPT for QCP/RMIQCP, SHOT for MIQCP)
option lp     = %SOLVER_LP%;
option mip    = %SOLVER_MIP%;
option qcp    = %SOLVER_QCP%;
option rmiqcp = %SOLVER_RMIQCP%;
option miqcp  = %SOLVER_MIQCP%;

t_start_wall = jnow;
converged_out = 0;
v_prev = 1e20;
k_used = 0;

* In TWO_STAGE mode, solve Stage-1 MIP once on initial nu_fix to determine binary siting z_cs
$ifthenE (%TWO_STAGE%=1)
  use_socp = 0;
  m_adm_primal_mip.optfile = 1;
  solve m_adm_primal_mip using mip minimizing V_obj;
  if (m_adm_primal_mip.modelstat = 1 or m_adm_primal_mip.modelstat = 8,
    z_cs.fx(n,t)$(a_act(n) and ta(t))  = round(z_cs.l(n,t));
    dz_cs.fx(n,t)$(a_act(n) and ta(t)) = round(dz_cs.l(n,t));
    z_fixed_once = 1;
    use_socp = %USE_SOCP%;
    put fconv;
    put "%RUN_TAG%,%ALG_MODE%,0,0,STAGE1_MIP,"
        V_obj.l:0:4 ","
        (sum(t$ta(t), DF(t)*C_inv.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_pdn.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_ce.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_tn.l(t))):0:4 ",0,0,"
        m_adm_primal_mip.modelstat:0:0 "," m_adm_primal_mip.solvestat:0:0 ","
        ((jnow - t_start_wall)*86400):0:2 /;
    putclose fconv;
  );
$endif

loop(k_out$(ord(k_out) <= K_max + 1 and converged_out = 0),
  k_used = ord(k_out) - 1;
  converged_in = 0;
  s_used = 0;

  if (adm_ok = 1,
    loop(s_in$(ord(s_in) <= S_max_in and converged_in = 0),
      s_used = ord(s_in);

*     Step 2: Solve inner dual LP Eq (62) (skip on very first step k0,s0)
      if (ord(k_out) > 1 or ord(s_in) > 1,
        solve m_adm_dual using lp minimizing obj_adm;
        if (m_adm_dual.modelstat = 1 or m_adm_dual.modelstat = 2,
          nu_fix(h,t)$ta(t) = max(0, nu_ddu.l(h,t));
        );
      );

*     Step 3: Solve relaxed problem Eq (42) with fixed nu_fix
$ifthenE (%TWO_STAGE%=1)
$ifthenE (%USE_SOCP%=1)
      m_adm_primal.optfile = 1;
      solve m_adm_primal using rmiqcp minimizing V_obj;
      last_mstat = m_adm_primal.modelstat;
      last_sstat = m_adm_primal.solvestat;
$else
      solve m_adm_primal_mip using rmip minimizing V_obj;
      last_mstat = m_adm_primal_mip.modelstat;
      last_sstat = m_adm_primal_mip.solvestat;
$endif
$else
      solve m_adm_primal using miqcp minimizing V_obj;
      last_mstat = m_adm_primal.modelstat;
      last_sstat = m_adm_primal.solvestat;
$endif

      v_curr = V_obj.l;
      rel_gap_in = abs(v_curr - v_prev) / max(1.0, abs(v_curr));
      hist_V(k_out,s_in)        = v_curr;
      hist_rel_diff(k_out,s_in) = rel_gap_in;
      hist_mstat(k_out,s_in)    = last_mstat;
      hist_sstat(k_out,s_in)    = last_sstat;
      hist_time_s(k_out,s_in)   = (jnow - t_start_wall) * 86400;

*     Log inner iteration
      put fconv;
      put "%RUN_TAG%,%ALG_MODE%," (ord(k_out)-1):0:0 "," (ord(s_in)):0:0 ",ADM_PRIMAL,"
          V_obj.l:0:4 ","
          (sum(t$ta(t), DF(t)*C_inv.l(t))):0:4 ","
          (sum(t$ta(t), DF(t)*V_pdn.l(t))):0:4 ","
          (sum(t$ta(t), DF(t)*V_ce.l(t))):0:4 ","
          (sum(t$ta(t), DF(t)*V_tn.l(t))):0:4 ","
          rel_gap_in:0:6 ",0,"
          last_mstat:0:0 "," last_sstat:0:0 ","
          ((jnow - t_start_wall)*86400):0:2 /;
      putclose fconv;

*     Update primal reference for next Eq (62)
      theta_pu_ref(n,h,t)$ta(t) = theta_pu.l(n,h,t);
      lam_p_ref(n,h,t)$ta(t)    = lam_p.l(n,h,t);
      lam_m_ref(n,h,t)$ta(t)    = lam_m.l(n,h,t);
      nu_ref(h,t)$ta(t)         = nu_fix(h,t);

      if (ord(s_in) > 1 and rel_gap_in < eps_in,
        converged_in = 1;
      );
      v_prev = v_curr;
    );
  );

* Outer Step (3): CCP convexified QC problem Eq (65)
  if (ccp_ok = 1,
    nu_ddu.l(h,t)$ta(t) = nu_ref(h,t);
    m_ccp_outer.optfile = 1;
$ifthenE (%TWO_STAGE%=1)
    solve m_ccp_outer using rmiqcp minimizing V_obj;
$else
    solve m_ccp_outer using miqcp minimizing V_obj;
$endif
    last_mstat = m_ccp_outer.modelstat;
    last_sstat = m_ccp_outer.solvestat;

    norm_gap_out = sqrt(
      sum((h,t)$ta(t), sqr(nu_ddu.l(h,t) - nu_ref(h,t)))
      + sum((n,h,t)$ta(t), sqr(theta_pu.l(n,h,t) - theta_pu_ref(n,h,t)))
    );
    hist_V_outer(k_out)  = V_obj.l;
    hist_norm_diff(k_out)= norm_gap_out;

    put fconv;
    put "%RUN_TAG%,%ALG_MODE%," (ord(k_out)-1):0:0 "," s_used:0:0 ",CCP_OUTER,"
        V_obj.l:0:4 ","
        (sum(t$ta(t), DF(t)*C_inv.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_pdn.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_ce.l(t))):0:4 ","
        (sum(t$ta(t), DF(t)*V_tn.l(t))):0:4 ","
        (abs(V_obj.l - v_prev)/max(1.0, abs(V_obj.l))):0:6 ","
        norm_gap_out:0:6 ","
        last_mstat:0:0 "," last_sstat:0:0 ","
        ((jnow - t_start_wall)*86400):0:2 /;
    putclose fconv;

*   Update reference point for next outer iteration
    nu_ref(h,t)$ta(t)         = max(0, nu_ddu.l(h,t));
    nu_fix(h,t)$ta(t)         = max(0, nu_ddu.l(h,t));
    theta_pu_ref(n,h,t)$ta(t) = theta_pu.l(n,h,t);
    lam_p_ref(n,h,t)$ta(t)    = lam_p.l(n,h,t);
    lam_m_ref(n,h,t)$ta(t)    = lam_m.l(n,h,t);
    v_prev = V_obj.l;

    if (norm_gap_out < eps_out,
      converged_out = 1;
    );
  else
*   ADM_ONLY mode terminates after inner loop
    converged_out = 1;
  );
);

Scalar total_elapsed_s;
total_elapsed_s = (jnow - t_start_wall) * 86400;
