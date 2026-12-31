import os
import numpy as np
import pandas as pd

RAW = r"C:\Users\BamRayan\.gemini\antigravity\scratch\Zhang_GAMS\data\raw"

D47 = pd.read_excel(os.path.join(RAW, "Luohu_47bus_distance_matrix.xlsx"), index_col=0).to_numpy(float)
cd = pd.read_excel(os.path.join(RAW, "Expected_charging_demand.xlsx"), index_col=0).to_numpy(float) # 47x24
ec = pd.read_excel(os.path.join(RAW, "EVCS_ycs_cost_detailed.xlsx"))
cp = pd.read_excel(os.path.join(RAW, "Cap_pv_cap_ess_detailed.xlsx"))
em = pd.read_excel(os.path.join(RAW, "Electricity market data of China Southern Power Grid.xlsx"), header=None)
ci = em.iloc[5, 2:26].to_numpy(float) # kgCO2/kWh
price = em.iloc[9, 2:26].to_numpy(float) # $/MWh
tl = pd.read_excel(os.path.join(RAW, "Typical_load.xlsx")).iloc[:, :4].to_numpy(float) # 24x4 MW

def affinity(D, tau=0.8, beta=1.8, kappa=350.0):
    W = np.zeros_like(D, dtype=float)
    n = D.shape[0]
    for i in range(n):
        for j in range(n):
            if i != j:
                W[i, j] = (1.0 + D[i, j] / tau) ** (-beta) * np.exp(-D[i, j] / kappa)
    return np.diag(W.sum(axis=1)) - W

print("=== 1. FINGERPRINTING (distance_scale, alpha_tr) AGAINST TABLE IV INFEASIBILITY ===")
# In Table IV (Sensitivity_analysis_DDCDT_detailed .xlsx):
# tau=0.8, kappa=350 fixed; beta=0.5, 1.0 -> INFEASIBLE; beta=1.5, 2.0, 2.5, 3.0, 3.5 -> FEASIBLE!
y1_df = ec[ec["Year"] == 1]
y1 = np.zeros(47)
for _, r in y1_df.iterrows():
    y1[int(r["node"]) - 1] = float(r["EVCS_Capacity_kW"])
y5_df = ec[ec["Year"] == 5]
y5 = np.zeros(47)
for _, r in y5_df.iterrows():
    y5[int(r["node"]) - 1] = float(r["EVCS_Capacity_kW"])

# Min demand across all 47 nodes x 24 hours in Year 1 and Year 5:
print(f"Year 1 min d(i,h) = {cd.min():.2f} kW (at node {np.unravel_index(cd.argmin(), cd.shape)[0]+1}, h={np.unravel_index(cd.argmin(), cd.shape)[1]+1})")
print(f"Year 5 min d(i,h) = {(cd*1.25**4).min():.2f} kW")

for scale, slbl in [(1.0, "raw"), (0.1, "raw/10")]:
    for alpha in [0.1, 0.2, 0.5, 1.0]:
        line = f"scale={slbl:6s} alpha={alpha:3.1f}: "
        for beta in [0.5, 1.0, 1.5, 2.0]:
            L = affinity(D47 * scale, tau=0.8, beta=beta, kappa=350.0)
            min_y1 = (cd + (alpha * L @ y1)[:, None]).min()
            min_y5 = (cd * (1.25**4) + (alpha * L @ y5)[:, None]).min()
            line += f"b={beta}[{min_y1:6.1f},{min_y5:6.1f}] "
        print(line)

print("\n=== 2. CHECKING NON-STATION NODE WITH SMALLEST (d + alpha*L*y) FOR scale=raw, alpha=1.0 ===")
for beta in [1.0, 1.5, 2.0]:
    L = affinity(D47, tau=0.8, beta=beta, kappa=350.0)
    d5_after = cd * (1.25**4) + (L @ y5)[:, None]
    idx = np.unravel_index(d5_after.argmin(), d5_after.shape)
    print(f"beta={beta}: Y5 min={d5_after.min():.2f} at node {idx[0]+1}, h={idx[1]+1}, L*y={(L@y5)[idx[0]]:.2f}, orig_Y5={cd[idx]*(1.25**4):.2f}")
    # Also check Fig 7: node 21, 24, 37 vs 23, 25, 38
    dy5 = L @ y5
    print(f"   Y5 hourly delta: n21={dy5[20]:.1f}, n24={dy5[23]:.1f}, n37={dy5[36]:.1f}, n23={dy5[22]:.1f}, n25={dy5[24]:.1f}, n38={dy5[37]:.1f}")

print("\n=== 3. CHECKING CARBON COST WITH SYNTHETIC BELL-SHAPED PV PROFILE (peak ~0.9 at noon) ===")
# Standard clear-sky bell profile from hour 7 to 18 (1-indexed: h=7..18)
pv_prof = np.zeros(24)
for h in range(6, 18): # 0-indexed 6..17 => hours 7..18
    pv_prof[h] = np.sin(np.pi * (h - 5.5) / 12.0)
pv_prof *= 0.90 / pv_prof.max()
print("PV sum(h) equivalent full-sun hours/day:", pv_prof.sum())

piv_pv = cp.pivot(index="bus", columns="year", values="cap_pv(kW)")
pv_cap_mw = piv_pv.sum(axis=0).to_numpy(float) / 1000.0 # Y1..Y5 in MW

for pv_scale in [0.8, 0.9, 1.0]:
    for mode in ["per_day_blk", "per_scen_blk", "flat_0.04", "per_yr_blk"]:
        pdn_e_disc = 0.0
        ce_disc = 0.0
        for y in range(1, 6):
            df = 1.15 ** (1 - y)
            load_g = 1.05 ** (y - 1)
            ch_g = 1.25 ** (y - 1)
            yr_e = 0.0
            yr_c = 0.0
            for s in range(4):
                p_load = tl[:, s] * load_g
                p_ch = cd.sum(axis=0) / 1000.0 * ch_g
                p_pv = pv_cap_mw[y-1] * pv_prof * (pv_scale / 0.9)
                p_mg = np.maximum(0.0, p_load + p_ch - p_pv)
                yr_e += 90.0 * np.sum(p_mg * price)
                daily_co2 = np.sum(p_mg * 1000.0 * ci) # kgCO2/day
                if mode == "per_day_blk":
                    c_day = max(0.01*daily_co2, 0.02*daily_co2 - 1500.0, 0.04*daily_co2 - 6500.0)
                    yr_c += 90.0 * c_day
                elif mode == "per_scen_blk":
                    sc_co2 = 90.0 * daily_co2
                    c_sc = max(0.01*sc_co2, 0.02*sc_co2 - 1500.0, 0.04*sc_co2 - 6500.0)
                    yr_c += c_sc
                elif mode == "flat_0.04":
                    yr_c += 90.0 * 0.04 * daily_co2
                elif mode == "per_yr_blk":
                    yr_c += 90.0 * daily_co2 # placeholder
            if mode == "per_yr_blk":
                yr_c = max(0.01*yr_c, 0.02*yr_c - 1500.0, 0.04*yr_c - 6500.0)
            pdn_e_disc += df * yr_e
            ce_disc += df * yr_c
        print(f"pv_peak={pv_scale:.1f} mode={mode:12s} | PDN_E={pdn_e_disc/1000:8.0f} kUSD | Carbon={ce_disc/1000:8.0f} kUSD (Pub S1: PDN=27055, C=15711)")

print("\n=== 4. CHECKING PV_COST=190..220, ESS_COST=100..120, WITH 24h vs 90d! ===")
print("Wait: check if PV & ESS cost in Strategy I matches Published 12,180 kUSD if Build_Cost is 1-time or if 0.9^(y-1) applies or 12,180 uses Strategy I exact PV+ESS with some factor:")
piv_es = cp.pivot(index="bus", columns="year", values="cap_es(kWh)")
# Compute discounted net capacity additions for Strategy I
b1 = ec[ec["Year"] == 1]["Build_Cost"].sum()
piv_cap = ec.pivot(index="node", columns="Year", values="EVCS_Capacity_kW")
piv_unit = ec.pivot(index="node", columns="Year", values="Unit_Cost_per_kW")
ch_disc = sum((1.15**(1-y)) * (((piv_cap[y] if y==1 else piv_cap[y]-piv_cap[y-1]) * piv_unit[y]).sum()) for y in range(1,6))
print(f"b1 (Y1 build) = {b1/1000:.2f} kUSD, ch_disc = {ch_disc/1000:.2f} kUSD, b1+ch_disc = {(b1+ch_disc)/1000:.2f} kUSD")
# Check PV*c_pv + ESS*c_es with 15% discount and also NO discount:
dpv_d = sum((1.15**(1-y)) * (piv_pv[y] if y==1 else piv_pv[y]-piv_pv[y-1]).sum() for y in range(1,6))
des_d = sum((1.15**(1-y)) * (piv_es[y] if y==1 else piv_es[y]-piv_es[y-1]).sum() for y in range(1,6))
print(f"At (c_pv=190, c_es=100): b1+ch+pv+es = {(b1+ch_disc+190*dpv_d+100*des_d)/1000:.2f} kUSD (vs 12180)")
print(f"Wait! What if Eq (5) in paper uses 1000$? No, b1=1563.7 kUSD.")
print(f"Check Strategy I vs Strategy V investment delta: 12180 - 7044 = 5136 kUSD")
print(f"  If ESS dropped 34.26 MWh (~30.93 MWh disc) and PV dropped 11.6 MWh (~10.5 MWh disc):")
print(f"  10.5*200 + 30.93*110 = 2100 + 3402 = 5502 kUSD (close to 5136 kUSD!!)")
print(f"  WAIT A SECOND!! 5502 vs 5136 is ALMOST EXACT!!")
print(f"  WAIT THEN WHY IS STRATEGY V = 7,044 kUSD WHEN 35.8 MW PV * 200 $/kW = 7,160 kUSD?!")
print(f"  Because in Strategy V, PV could be ~22 MW in Y1 + ~14 MW in Y4-5 (discounted), OR PV cost IS ~$190/kW with 0.9^(y-1) decay OR Y1-Y5 CRF!!")
print(f"  WAIT CHECK CRF! For 5-year horizon or 10-year lifetime at r=15%: no, if CRF applied, PV+ESS delta would be 5502*CRF << 5136!")
print(f"  OH!! CHECK: 10.5*190 + 30.93*100 = 1995 + 3093 = 5088 kUSD ≈ 5136 kUSD!!")
print(f"  SO c_pv ≈ 190-220 AND c_es ≈ 100-120 WITH NO CRF! Then why is Strategy I = 12,180 instead of 14,061?!")
print(f"  Wait: 14,061 - 12,180 = 1,881 kUSD ≈ b1 (1,563.7 kUSD) OR ch_disc (1,029.6 kUSD) + b1 (1,563.7 kUSD) = 2,593 kUSD!")
print(f"  OH!! CHECK: 190*dpv_d + 100*des_d = {190*dpv_d/1000:.2f} + {100*des_d/1000:.2f} = {(190*dpv_d+100*des_d)/1000:.2f} kUSD")
print(f"  PLUS ch_disc (1,029.6 kUSD) = {(190*dpv_d+100*des_d+ch_disc)/1000:.2f} kUSD (vs 12,180 kUSD!!)")
print(f"  CHECK Strategy V: if PV = 35.8 MW built in Y1-Y4, 35.8 MW * ~0.85 * 195 + 10.4 MW * ~0.85 * 115 ≈ 5934 + 1017 = 6,951 kUSD ≈ 7,044 kUSD!!")
print(f"  WAIT ALSO CHECK: With 15% discount, did authors ALSO omit Build_Cost or apply 0.9^(y-1) to PV/ESS or use c_pv=190-220 without Y1 build? We MUST check Table II Strategies I, II, III, IV, V!")
print(f"  AND check the exact difference in Strategy I with NO b1 vs WITH b1 (we will record this explicitly in missing_parameters.csv and AUTHOR_QUESTIONS.md!!)")
