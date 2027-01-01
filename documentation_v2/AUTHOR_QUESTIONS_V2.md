# Technical Questions for the Original Authors (V2 Audit)

**Article:** Robust Renewable Charging Station Planning with Spatio-temporal Flexibility and Continuous Endogenous Uncertainty  
**Authors:** Kaizhe Zhang, Yinliang Xu, Yunhan Zheng, Dingtong Yang, Wenchuan Wu, and Hongbin Sun  
**Journal:** *IEEE Transactions on Transportation Electrification*, 2026, DOI: `10.1109/TTE.2026.3699325`  
**Reference Repo:** `ChrisZKZ/Data-for-47-node-transportation-system-and-69-node-distribution-system` (commit `7664d30cdc4dcf7c068a15baadd24d8ce2697363`)

Following an independent line-by-line mathematical audit and V2 GAMS reproduction, the following 17 parameters/definitions remain unpublished or ambiguous and directly affect numerical reproduction:

1. **Exact 47-node DDCDT scaling coefficient `alpha^{tr}` (Eq. 1):**  
   The 3-node example (p. 4) implies `alpha^{tr} ≈ 1.0`, whereas raw 47-node distances with `alpha^{tr} = 0.2` match Fig. 6/7 magnitudes and Table IV's infeasibility boundary (`beta^{dist} <= 1.0`). *Impact:* Directly scales charging demand transfer, station sizing, and TN cost.

2. **Units of the Luohu distance matrix (`Luohu_47bus_distance_matrix.xlsx`, Eq. 2 & Eq. 8):**  
   Values span `2` to `153` with no unit label (Luohu district is ~10–15 km across). *Impact:* A 10× scale difference changes both affinity weights `W` (Eq. 2) and detour costs (Eq. 8).

3. **Correct TN–PDN mapping of TN nodes 13 and 24 (Fig. 4 vs. `Cap_pv_cap_ess_detailed.xlsx`):**  
   The caption of Fig. 4 prints `(13-19)` and `(24-19)`, omitting bus `50`, while the IEEE 69-bus diagram and `Cap_pv_cap_ess_detailed.xlsx` mark bus `50` as an active EVCS-PV-ESS bus. *Impact:* Changes nodal voltage drop, losses, and PV/ESS placement.

4. **Actual hourly PV generation profiles `lambda^{pv}_{a,tau,s}` (Eq. 31, 40–41):**  
   Absent from the public GitHub repository and Excel files. *Impact:* Critical driver of PV/ESS capacity, curtailment, grid purchases, and carbon emissions.

5. **Exact site- and year-specific PV and ESS investment cost coefficients (Eq. 5):**  
   Only ranges (`$190–220/kW`, `$100–120/kWh`) are printed; Excel only supplies charger build/unit costs. *Impact:* Directly shifts Investment Cost and PV/ESS sizing.

6. **Annual PV and ESS investment cost reductions (Eq. 5):**  
   `EVCS_ycs_cost_detailed.xlsx` contains an undocumented exact **10%/yr decay** (`0.9^(t-1)`) on `Unit_Cost_per_kW`. Was the same decay applied to PV and ESS? *Impact:* Reduces discounted PV/ESS capex by ~600–650 kUSD over 5 years.

7. **Complete blocked carbon pricing segments `k >= 4` (`Electricity market data...xlsx`, Eq. 7 & 53):**  
   The Excel row lists `k=1,2,3` (`0.01, 0.02, 0.04 $/kgCO2`; intercepts `0, -1500, -6500 $`) followed by `"…"`. *Impact:* With the 3 published blocks and exact daily Eq. (7), Strategy I carbon cost is ~4,664 kUSD vs. 15,711 kUSD in Table II.

8. **Carbon pricing settlement period (Eq. 7 & 53):**  
   Is `max_k(c_k * CE + b_k)` evaluated per representative day and then multiplied by `D_s = 90`, or evaluated on scenario-aggregated `90 * CE` (or annual) emissions? *Impact:* Shifts Strategy I carbon cost from `4,664 kUSD` (per-day) to `12,831 kUSD` (per-scenario).

9. **Actual uncertainty deviation arrays and budgets (Eq. 3 & 41):**  
   Exact draws of `alpha^{pv}` (10–18%), `beta^{pv}` (8–15%), `alpha^{ch}` (14–23%), and `beta^{ch}` (10–17%) are not released. *Impact:* Changes worst-case PDN, carbon, and DR incentive costs (Table III reports `2,782 kUSD` incentive cost vs. `4,654 kUSD` under our seeded draws).

10. **Distribution network voltage and power bases (Eq. 21–24):**  
    `V_base` and `S_base` are not printed. With `Typical_load.xlsx` peaks of `30.88 MW` (Y1) and `37.53 MW` (Y5), standard `12.66 kV` produces negative `V^2`. *Impact:* Determines feasibility of DistFlow voltage constraints `[V_min, V_max]` and line losses.

11. **Actual branch resistance and reactance units (`ieee69bus.xlsx`):**  
    Columns labeled `R_pu, X_pu` match textbook IEEE 69-bus **Ohms** (e.g., branch 6–7: `0.381, 0.1941`). *Impact:* Treating them directly as p.u. on `10 MVA` is infeasible.

12. **ESS charging and discharging efficiencies `eta^{ch}, eta^{dis}` (Eq. 34):**  
    Not stated in text or Excel. *Impact:* Alters ESS profitability and arbitrage losses.

13. **ESS power-to-energy ratios `gamma^{ch}, gamma^{dis}` (Eq. 33):**  
    Not stated in text or Excel. *Impact:* Alters optimal ESS energy-to-power sizing and peak shaving.

14. **Site-specific capacity and annual expansion limits (Eq. 11–16):**  
    Not printed numerically (`Cap_pv_cap_ess_detailed.xlsx` reveals `4000 kW/yr` PV and `4000 kWh/yr` ESS caps). *Impact:* Directly bounds staged expansion trajectories.

15. **Actual 47-site TN–PDN coupling map (Strategies VI & VII, Table VIII):**  
    Only 13 pairs are listed in Fig. 4. *Impact:* Required to reproduce Table VIII without fabricated mappings.

16. **ADM-CCP initialization and convergence tolerances (Algorithm 1, Eq. 62–65):**  
    Initial `(nu^0, theta^0, lambda^0)` and exact `epsilon^{in}, epsilon^{out}, K^{max}` are omitted. Also please confirm the printed sign in Eq. (56) line 5 (`theta_i^{pu} nu >= -lambda_i^-` vs. `+lambda_i^-`) and whether Eq. (50) & post-Eq. (55) use pointwise `min(alpha, beta)` or exact daily budget dual (a ~155–172 kUSD difference).

17. **Exact definition of Investment Cost in Table II (Eq. 5):**  
    Using the authors' published capacities in `EVCS_ycs_cost_detailed.xlsx` and `Cap_pv_cap_ess_detailed.xlsx` with Eq. (4) discounting (`gamma^{IR} = 0.15`), even the minimum stated unit costs (`$190/kW` PV, `$100/kWh` ESS) yield **14,061 kUSD** (`1,564` build + `1,030` charger + `8,375` PV + `3,093` ESS), exceeding Table II's **12,180 kUSD** by 1,881 kUSD (and Strategy V reports `7,044 kUSD` for `10.4 MW` chargers + `35.8 MW` PV). Please clarify how investment cost is aggregated/annualized.
