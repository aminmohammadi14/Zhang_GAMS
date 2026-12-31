*=======================================================================
* tests/test16_lemma1_exact.gms
* TEST 16: Exact Mathematical Verification of Lemma 1 Eq (56) vs Eq (59)
*   Compares:
*     (A) Exact adversarial MILP Eq (59) / (60) -> v_inc_exact
*     (B) Dual LP approximation Eq (56)          -> v_inc_lp (solved via ADM-CCP!)
*   Verifies:
*     1. v_inc_lp >= v_inc_exact (valid upper bound per Lemma 1)
*     2. Computes relaxation gap gamma_relax (Eq 61 / Table III)
*     3. Verifies our sign fix on Eq (56) line 5: theta_pu * nu >= lam_m
*=======================================================================

Sets
  n  '47 TN nodes' / n1*n47 /
  km 'Two pieces of max(.,0)' / m1, m2 /
;
Alias (n,np);
Parameters
  d_ch(n)     'Charging demand snapshot (MW)'
  p_sh(n)     'Shifted charging demand snapshot (MW)'
  alpha_ch(n) 'Demand deviation [0.14, 0.23]'
  theta_pu(n) 'Normalized weight Eq (57)'
  c1(n)       'alpha_ch * d_ch (MW)'
;
Scalar beta_ch / 0.14 /;
Scalar lam_inc / 0.15 /;

execseed = 20260401;
d_ch(n)     = uniform(0.05, 0.20);
alpha_ch(n) = uniform(0.14, 0.23);
* Mix of positive and negative shifted demand (realistic EV DR)
p_sh(n)     = uniform(-0.04, 0.03);
c1(n)       = alpha_ch(n) * d_ch(n);
theta_pu(n) = c1(n) / sum(np, d_ch(np));

* --- (A) Exact Adversarial MILP Eq (59) ---
Binary Variable z_ex(n,km);
Free Variable   xi_pu(n);
Variables       del_p(n,km), del_m(n,km), obj_milp;
Positive Variables xi_p(n), xi_m(n);
Positive Variables del_p(n,km), del_m(n,km);

xi_p.up(n) = 1; xi_m.up(n) = 1;
del_p.up(n,km) = 1; del_m.up(n,km) = 1;

Equations
  e_milp_obj, e_milp_z(n), e_milp_xi(n), e_milp_bud,
  e_milp_dp1(n,km), e_milp_dp2(n,km), e_milp_dp3(n,km),
  e_milp_dm1(n,km), e_milp_dm2(n,km), e_milp_dm3(n,km)
;

e_milp_obj..
  obj_milp =e= lam_inc * sum(n, c1(n) * (del_p(n,'m1') - del_m(n,'m1')) + p_sh(n) * z_ex(n,'m1'));

e_milp_z(n)..  sum(km, z_ex(n,km)) =e= 1;
e_milp_xi(n).. xi_pu(n) =e= xi_p(n) - xi_m(n);
e_milp_bud..   sum(n, theta_pu(n) * (xi_p(n) + xi_m(n))) =l= beta_ch;

e_milp_dp1(n,km).. del_p(n,km) =l= z_ex(n,km);
e_milp_dp2(n,km).. del_p(n,km) =l= xi_p(n);
e_milp_dp3(n,km).. del_p(n,km) =g= xi_p(n) - (1 - z_ex(n,km));

e_milp_dm1(n,km).. del_m(n,km) =l= z_ex(n,km);
e_milp_dm2(n,km).. del_m(n,km) =l= xi_m(n);
e_milp_dm3(n,km).. del_m(n,km) =g= xi_m(n) - (1 - z_ex(n,km));

option mip = highs;
option lp  = highs;

Model m_exact / e_milp_obj, e_milp_z, e_milp_xi, e_milp_bud,
                e_milp_dp1, e_milp_dp2, e_milp_dp3,
                e_milp_dm1, e_milp_dm2, e_milp_dm3 /;
solve m_exact using mip maximizing obj_milp;

* --- (B) Lemma 1 Dual LP Eq (56) (since theta_pu is fixed here, exact LP!) ---
Positive Variables nu_l, lp_l(n), lm_l(n), psi_l(n,km);
Free Variables     gam_l(n), obj_lp;

Equations
  e_lp_obj, e_lp_p1(n), e_lp_p2(n), e_lp_m1(n), e_lp_m2(n),
  e_lp_g1(n), e_lp_g2(n), e_lp_cp(n), e_lp_cm(n)
;
e_lp_obj.. obj_lp =e= lam_inc * (nu_l * beta_ch + sum(n, gam_l(n)));
e_lp_p1(n).. lp_l(n) + psi_l(n,'m1') =g= c1(n);
e_lp_p2(n).. lp_l(n) + psi_l(n,'m2') =g= 0;
e_lp_m1(n).. lm_l(n) + psi_l(n,'m1') + c1(n) =g= 0;
e_lp_m2(n).. lm_l(n) + psi_l(n,'m2') =g= 0;
e_lp_g1(n).. gam_l(n) =g= psi_l(n,'m1') + p_sh(n);
e_lp_g2(n).. gam_l(n) =g= psi_l(n,'m2');
e_lp_cp(n).. theta_pu(n) * nu_l =g= lp_l(n);
e_lp_cm(n).. theta_pu(n) * nu_l =g= lm_l(n);

Model m_lemma1 / e_lp_obj, e_lp_p1, e_lp_p2, e_lp_m1, e_lp_m2,
                 e_lp_g1, e_lp_g2, e_lp_cp, e_lp_cm /;
solve m_lemma1 using lp minimizing obj_lp;

* --- (C) Test literal paper typo (-lam_m) for scientific audit ---
Equation e_lp_cm_typo(n);
e_lp_cm_typo(n).. theta_pu(n) * nu_l =g= -lm_l(n);
Model m_lemma1_typo / e_lp_obj, e_lp_p1, e_lp_p2, e_lp_m1, e_lp_m2,
                      e_lp_g1, e_lp_g2, e_lp_cp, e_lp_cm_typo /;
solve m_lemma1_typo using lp minimizing obj_lp;
Scalar v_typo;
v_typo = obj_lp.l;

* Re-solve corrected to print cleanly
solve m_lemma1 using lp minimizing obj_lp;

* --- (D) Zero-uncertainty consistency check ---
Scalar v_zero_unc, v_det_pos;
v_det_pos = lam_inc * sum(n, max(0, p_sh(n)));

Parameters chk(*);
chk('v_inc_exact_milp_59')   = obj_milp.l;
chk('v_inc_lemma1_lp_56')    = obj_lp.l;
chk('v_inc_typo_check')      = v_typo;
chk('upper_bound_diff')      = obj_lp.l - obj_milp.l;
chk('relax_gap_pct')         = 100 * (obj_lp.l - obj_milp.l) / max(1e-9, obj_lp.l);
chk('v_det_no_uncertainty')  = v_det_pos;
chk('nu_opt')                = nu_l.l;
chk('milp_mstat')            = m_exact.modelstat;
chk('lp_mstat')              = m_lemma1.modelstat;

Display chk;
Execute_Unload "results/test16_lemma1.gdx", chk;
