*=======================================================================
* tests/v2_eq49_all120.gms
* Independent audit of Eq (49) across ALL 120 (h,t) combinations
* using fixed d_ch & P_sh from V1 results/res_strat1.gdx.
* Compares:
*   1. Exact adversarial MILP Eq (59) per (h,t)
*   2. Lemma 1 Dual LP Eq (56) per (h,t) (optimal nu vs fixed nu=1)
*   3. Table III published TN incentive cost (2781.980 kUSD)
*=======================================================================

$setglobal GDXPATH data/processed/input_data.gdx
$include "model/sets_and_params.gms"
$include "tests/v2_strat1_fixed_eq49.inc"

* Subsets for single (h,t) solve loop
Set ha(h) 'Single active hour';
Set t1a(t) 'Single active year';

* Exact MILP Eq (59) variables (for one (h,t) at a time)
Binary Variable z_ex(n,km);
Positive Variables xi_p(n), xi_m(n), del_p(n,km), del_m(n,km);
Free Variable obj_ex;
xi_p.up(n) = 1; xi_m.up(n) = 1;
del_p.up(n,km) = 1; del_m.up(n,km) = 1;

Parameter c1_cur(n), th_cur(n), psh_cur(n), beta_cur;

Equations
  e_ex_obj, e_ex_z(n), e_ex_bud,
  e_ex_dp1(n,km), e_ex_dp2(n,km), e_ex_dp3(n,km),
  e_ex_dm1(n,km), e_ex_dm2(n,km), e_ex_dm3(n,km)
;
e_ex_obj.. obj_ex =e= lam_inc * sum(n, c1_cur(n)*(del_p(n,'m1') - del_m(n,'m1')) + psh_cur(n)*z_ex(n,'m1'));
e_ex_z(n).. sum(km, z_ex(n,km)) =e= 1;
e_ex_bud..  sum(n, th_cur(n)*(xi_p(n) + xi_m(n))) =l= beta_cur;
e_ex_dp1(n,km).. del_p(n,km) =l= z_ex(n,km);
e_ex_dp2(n,km).. del_p(n,km) =l= xi_p(n);
e_ex_dp3(n,km).. del_p(n,km) =g= xi_p(n) - (1 - z_ex(n,km));
e_ex_dm1(n,km).. del_m(n,km) =l= z_ex(n,km);
e_ex_dm2(n,km).. del_m(n,km) =l= xi_m(n);
e_ex_dm3(n,km).. del_m(n,km) =g= xi_m(n) - (1 - z_ex(n,km));

Model m_ex / e_ex_obj, e_ex_z, e_ex_bud, e_ex_dp1, e_ex_dp2, e_ex_dp3, e_ex_dm1, e_ex_dm2, e_ex_dm3 /;

* Lemma 1 LP Eq (56) (for one (h,t) at a time)
Positive Variables nu_cur, lp_cur(n), lm_cur(n), psi_cur(n,km);
Free Variables gam_cur(n), obj_lp;
Equations
  e_lp_obj, e_lp_p1(n), e_lp_p2(n), e_lp_m1(n), e_lp_m2(n),
  e_lp_g1(n), e_lp_g2(n), e_lp_cp(n), e_lp_cm(n)
;
e_lp_obj.. obj_lp =e= lam_inc * (nu_cur * beta_cur + sum(n, gam_cur(n)));
e_lp_p1(n).. lp_cur(n) + psi_cur(n,'m1') =g= c1_cur(n);
e_lp_p2(n).. lp_cur(n) + psi_cur(n,'m2') =g= 0;
e_lp_m1(n).. lm_cur(n) + psi_cur(n,'m1') + c1_cur(n) =g= 0;
e_lp_m2(n).. lm_cur(n) + psi_cur(n,'m2') =g= 0;
e_lp_g1(n).. gam_cur(n) =g= psi_cur(n,'m1') + psh_cur(n);
e_lp_g2(n).. gam_cur(n) =g= psi_cur(n,'m2');
e_lp_cp(n).. th_cur(n) * nu_cur =g= lp_cur(n);
e_lp_cm(n).. th_cur(n) * nu_cur =g= lm_cur(n);

Model m_lp / e_lp_obj, e_lp_p1, e_lp_p2, e_lp_m1, e_lp_m2, e_lp_g1, e_lp_g2, e_lp_cp, e_lp_cm /;

option lp = highs;
option mip = highs;
option optcr = 1e-4;
option solprint = off;
option limrow = 0;
option limcol = 0;
m_ex.optfile = 0;

Parameters
  res_milp(t,h)    'Exact MILP v_inc (kUSD/hr)'
  res_milp_bd(t,h) 'Exact MILP best bound (kUSD/hr)'
  res_lp_opt(t,h)  'Lemma 1 LP opt nu v_inc (kUSD/hr)'
  res_lp_nu1(t,h)  'Lemma 1 LP fixed nu=1 v_inc (kUSD/hr)'
  res_nu_opt(t,h)  'Optimal nu from Lemma 1 LP'
  res_gap_pct(t,h) 'Relaxation gap % (LP - MILP)/LP'
  res_mstat(t,h)   'MILP modelstat'
;

File fout / "validation_v2/eq49_all120.csv" /;
put fout;
put "year,hour,milp_obj,milp_bound,milp_mstat,lp_opt_nu,lp_fix_nu1,nu_opt,relax_gap_pct,budget_used_frac" /;
putclose fout;
fout.ap = 1;

Scalar tot_milp, tot_milp_bd, tot_lp_opt, tot_lp_nu1, b_used;
tot_milp = 0; tot_milp_bd = 0; tot_lp_opt = 0; tot_lp_nu1 = 0;

loop((t,h),
  c1_cur(n)  = alpha_ch(n,h) * d_ch_fix(n,h,t);
  th_cur(n)  = c1_cur(n) / max(1e-6, d_ch0_tot(h,t));
  psh_cur(n) = p_sh_fix(n,h,t);
  beta_cur   = beta_ch(h);

* 1. Exact MILP
  solve m_ex using mip maximizing obj_ex;
  res_milp(t,h)    = obj_ex.l;
  res_milp_bd(t,h) = m_ex.objest;
  res_mstat(t,h)   = m_ex.modelstat;
  b_used = sum(n, th_cur(n) * (xi_p.l(n) + xi_m.l(n))) / max(1e-9, beta_cur);

* 2. Lemma 1 LP (free nu >= 0)
  nu_cur.lo = 0; nu_cur.up = 100;
  solve m_lp using lp minimizing obj_lp;
  res_lp_opt(t,h) = obj_lp.l;
  res_nu_opt(t,h) = nu_cur.l;

* 3. Lemma 1 LP (fixed nu = 1)
  nu_cur.fx = 1.0;
  solve m_lp using lp minimizing obj_lp;
  res_lp_nu1(t,h) = obj_lp.l;

  res_gap_pct(t,h) = 100 * (res_lp_opt(t,h) - res_milp(t,h)) / max(1e-9, res_lp_opt(t,h));

  tot_milp    = tot_milp    + DF(t) * 4 * D_s * res_milp(t,h);
  tot_milp_bd = tot_milp_bd + DF(t) * 4 * D_s * res_milp_bd(t,h);
  tot_lp_opt  = tot_lp_opt  + DF(t) * 4 * D_s * res_lp_opt(t,h);
  tot_lp_nu1  = tot_lp_nu1  + DF(t) * 4 * D_s * res_lp_nu1(t,h);

  put fout;
  put t.tl:0 "," h.tl:0 "," res_milp(t,h):0:8 "," res_milp_bd(t,h):0:8 "," res_mstat(t,h):0:0 ","
      res_lp_opt(t,h):0:8 "," res_lp_nu1(t,h):0:8 "," res_nu_opt(t,h):0:8 ","
      res_gap_pct(t,h):0:6 "," b_used:0:6 /;
  putclose fout;
);

Parameters eq49_sum(*);
eq49_sum('tot_milp_inc_kusd')   = tot_milp;
eq49_sum('tot_milp_bd_kusd')    = tot_milp_bd;
eq49_sum('tot_lp_opt_nu_kusd')  = tot_lp_opt;
eq49_sum('tot_lp_fix_nu1_kusd') = tot_lp_nu1;
eq49_sum('max_nu_opt')          = smax((t,h), res_nu_opt(t,h));
eq49_sum('min_nu_opt')          = smin((t,h), res_nu_opt(t,h));
eq49_sum('avg_gap_pct')         = sum((t,h), res_gap_pct(t,h)) / 120;
eq49_sum('max_gap_pct')         = smax((t,h), res_gap_pct(t,h));
Display eq49_sum;
Execute_Unload "validation_v2/eq49_all120.gdx", eq49_sum, res_milp, res_milp_bd, res_lp_opt, res_lp_nu1, res_nu_opt, res_gap_pct;
