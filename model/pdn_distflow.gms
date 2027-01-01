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
