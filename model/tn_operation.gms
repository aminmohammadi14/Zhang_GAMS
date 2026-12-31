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
