# Technical Questions for the Original Authors

**Article:** Robust Renewable Charging Station Planning with Spatio-temporal Flexibility and Continuous Endogenous Uncertainty  
**Authors:** Kaizhe Zhang, Yinliang Xu, Yunhan Zheng, Dingtong Yang, Wenchuan Wu, and Hongbin Sun  
**Journal:** *IEEE Transactions on Transportation Electrification*, 2026, DOI: `10.1109/TTE.2026.3699325`

During an independent line-by-line audit and GAMS reproduction of the paper and its GitHub dataset (`ChrisZKZ/Data-for-47-node-transportation-system-and-69-node-distribution-system`, commit `7664d30cdc4dcf7c068a15baadd24d8ce2697363`), we identified the following genuinely missing or ambiguous items that prevent exact bit-for-bit numerical reproduction:

1. **TN–PDN Coupling Mapping Ambiguity (Figure 4 vs. `Cap_pv_cap_ess_detailed.xlsx`):**
   - The caption of Fig. 4 lists `(13-19)` and `(24-19)`, assigning both transportation nodes 13 and 24 to distribution bus 19 and omitting bus 50.
   - However, the IEEE 69-bus diagram in Fig. 4 marks **bus 50** as a green EVCS-PV-ESS candidate dot, and `Cap_pv_cap_ess_detailed.xlsx` reports optimal PV and ESS capacities at **bus 50** (and all other 7 green dots: 10, 19, 23, 35, 46, 57, 65).
   - **Question:** Which transportation node is actually paired with distribution bus 50 (node 24, node 13, or another node)?

2. **Scaling Factor `alpha^{tr}` and Distance Matrix Units in Equations (1)–(2):**
   - The 3-node illustrative example on p. 4 (`d = 5 km`, `y_cs = [200, 100, 0]`, `d_after ≈ [108, 100, 92]`) implies `alpha^{tr} ≈ 1.0`.
   - `Luohu_47bus_distance_matrix.xlsx` contains values ranging from `2` to `153` with no unit header. Feeding the raw values directly into Eq. (2) with `alpha^{tr} = 0.2` closely reproduces both the transfer magnitudes in Fig. 6/Fig. 7 and the infeasibility boundary at `beta^{dist} <= 1.0` in Table IV.
   - **Question:** What exact value of `alpha^{tr}` and what distance unit/scaling factor were used in the 47-node case study?

3. **Investment Cost Reconciliation (Table II vs. `EVCS_ycs_cost_detailed.xlsx` & `Cap_pv_cap_ess_detailed.xlsx`):**
   - `EVCS_ycs_cost_detailed.xlsx` provides exact `Build_Cost` (108.8k–131.5k USD) and `Unit_Cost_per_kW` (108.5–143.9 USD/kW in Year 1), with an undocumented exact **10% annual cost reduction** (`0.9^(t-1)`) from Year 1 to Year 5.
   - Using the published Year 1–5 capacities from `EVCS_ycs_cost_detailed.xlsx` and `Cap_pv_cap_ess_detailed.xlsx`, discounted at `gamma^{IR} = 0.15` via Eq. (4), even the **lower end** of the published PV ($190/kW) and ESS ($100/kWh) cost ranges produces **14,061 kUSD** (2,593 kUSD build+charger + 8,375 kUSD PV + 3,093 kUSD ESS), which exceeds the published Strategy I investment cost of **12,180 kUSD** in Table II by ~1,881 kUSD.
   - **Question:** Were PV/ESS unit costs lower than the stated ranges, did PV/ESS also include a `0.9^(t-1)` annual cost decay or capital recovery factor, or was `Build_Cost` treated differently in the investment cost sum?

4. **Blocked Carbon Price Segments Beyond `k = 3` (`Electricity market data of China Southern Power Grid.xlsx`):**
   - The worksheet lists `bce = [0, -1500, -6500]` USD and `Cce = [0.01, 0.02, 0.04]` USD/kgCO2, followed by `"…"`.
   - Under the 3 published blocks, our preliminary estimate of 5-year discounted carbon cost is ~11.7 M$ (with typical PV curtailment), whereas Table II reports **15,711 kUSD** for Strategy I and **18,258 kUSD** for Strategy V.
   - **Question:** What are the exact remaining blocked carbon price slopes `c^{ce}_k` and intercepts `b^{ce}_k` for `k >= 4`, and is Eq. (7) evaluated on daily or scenario-aggregated emissions?

5. **Missing PV Normalized Generation Profile (`lambda^{pv}_{a,tau,s}`):**
   - The GitHub repository does not include hourly PV capacity factor / irradiance data for the 4 representative days (or nodal variation across the 8 PV sites).
   - **Question:** Could the authors share the exact normalized PV profile array used in the simulations?

6. **Missing Exact Cost, Uncertainty, and Technical Parameter Arrays:**
   - Exact site- and year-specific `c^{pv}_{a,t}` ($190–220/kW) and `c^{es}_{a,t}` ($100–120/kWh).
   - Exact draws of `alpha^{pv}_{b,tau,s}` (10–18%), `beta^{pv}_{b,s}` (8–15%), `alpha^{ch}_{i,tau}` (14–23%), and `beta^{ch}_{tau}` (10–17%).
   - Exact IEEE 69-bus base voltage / `S_base` conversion (the `R_pu, X_pu` columns match standard IEEE 69-bus **Ohms**, e.g., branch 6–7 has `0.381, 0.1941`).
   - Exact ESS parameters (`eta^{ch}`, `eta^{dis}`, `gamma^{ch}`, `gamma^{dis}`, SOC bounds) and operational limits (`V_min`, `V_max`, `I_max`, `P^{mg}_{max}`, `Q^{mg}_{max}`).
   - Exact charging station capacity bounds (`y^{cs}_{min/max}`, `Delta y^{cs}_{min/max}`) and number of detour cost blocks `K^{dist}`.
   - Exact 47-site TN–PDN bus mapping used in Strategies VI and VII (Table VIII).
   - Exact ADM-CCP tolerances (`epsilon^{in}`, `epsilon^{out}`, `K^{max}`) and Strategy IV scenario set (`N_s`, realizations).
