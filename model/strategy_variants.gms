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
