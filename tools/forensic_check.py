import os
import numpy as np
import pandas as pd

RAW = r"C:\Users\BamRayan\.gemini\antigravity\scratch\Zhang_GAMS\data\raw"

# 1. Check 3-node example exactly
def affinity(D, tau=0.8, beta=1.8, kappa=350.0):
    n = D.shape[0]
    W = np.zeros_like(D, dtype=float)
    for i in range(n):
        for j in range(n):
            if i != j:
                W[i, j] = (1.0 + D[i, j] / tau) ** (-beta) * np.exp(-D[i, j] / kappa)
    L = np.diag(W.sum(axis=1)) - W
    return W, L

D3 = np.array([[0, 5, 5], [5, 0, 5], [5, 5, 0]], dtype=float)
W3, L3 = affinity(D3)
y3 = np.array([200, 100, 0], dtype=float)
d3 = np.array([100, 100, 100], dtype=float)
print("=== 3-NODE EXAMPLE ===")
print("w(5km) =", W3[0, 1])
print("L3 @ y3 =", L3 @ y3)
print("d3 + 1.0 * L3 @ y3 =", d3 + 1.0 * (L3 @ y3))

# 2. Check 47-node DDCDT transfer magnitude in Year 5 using published y_cs
D47 = pd.read_excel(os.path.join(RAW, "Luohu_47bus_distance_matrix.xlsx"), index_col=0).to_numpy(float)
ec = pd.read_excel(os.path.join(RAW, "EVCS_ycs_cost_detailed.xlsx"))
y5_df = ec[ec["Year"] == 5]
y5 = np.zeros(47)
for _, row in y5_df.iterrows():
    y5[int(row["node"]) - 1] = float(row["EVCS_Capacity_kW"])

print("\n=== 47-NODE DDCDT TRANSFER MAGNITUDE (Year 5 y_cs) ===")
for scale, lbl in [(1.0, "raw (1x)"), (0.1, "raw/10 (0.1x)"), (0.01, "raw/100")]:
    _, L47 = affinity(D47 * scale)
    delta = L47 @ y5
    print(f"scale={lbl:13s}: min={delta.min():8.2f}, max={delta.max():8.2f}, node37={delta[36]:8.2f}, node21={delta[20]:8.2f}, node24={delta[23]:8.2f}, node23={delta[22]:8.2f}, node25={delta[24]:8.2f}, node38={delta[37]:8.2f}")
    # Daily sum = 24 * delta!
    print(f"   24h daily transfer: min={24*delta.min():9.1f}, max={24*delta.max():9.1f}, node37={24*delta[36]:9.1f}, node21={24*delta[20]:9.1f}, node24={24*delta[23]:9.1f}, node23={24*delta[22]:9.1f}, node25={24*delta[24]:9.1f}")

# 3. Check Fig 7 spatial charging demand in Year 5:
cd = pd.read_excel(os.path.join(RAW, "Expected_charging_demand.xlsx"), index_col=0).to_numpy(float)
cd_y5_daily = cd.sum(axis=1) * (1.25 ** 4)
print("\n=== YEAR 5 DAILY ORIGINAL DEMAND (kWh/day) ===")
for n in [1, 2, 6, 13, 21, 23, 24, 25, 35, 37, 38, 43]:
    print(f"  node {n:2d}: orig_Y5={cd_y5_daily[n-1]:.1f} kWh/day (hourly mean={cd_y5_daily[n-1]/24:.1f} kW)")

# 4. Check Table VII Investment cost ratio vs gamma_IR using published Y1-Y5 capacities
cp = pd.read_excel(os.path.join(RAW, "Cap_pv_cap_ess_detailed.xlsx"))
piv_cap = ec.pivot(index="node", columns="Year", values="EVCS_Capacity_kW")
piv_build = ec.pivot(index="node", columns="Year", values="Build_Cost")
piv_unit = ec.pivot(index="node", columns="Year", values="Unit_Cost_per_kW")
piv_pv = cp.pivot(index="bus", columns="year", values="cap_pv(kW)")
piv_es = cp.pivot(index="bus", columns="year", values="cap_es(kWh)")

print("\n=== TABLE VII DISCOUNT FACTOR RATIO CHECK ===")
tbl7_inv = {0.05: 13362, 0.075: 13062, 0.10: 12404, 0.125: 12285, 0.15: 12180}
for decay in [1.0, 0.9]:
    print(f"-- decay={decay} --")
    for g, pub_inv in tbl7_inv.items():
        tot = 0.0
        for y in range(1, 6):
            df = (1 + g) ** (1 - y)
            b = piv_build[y].sum() if y == 1 else 0.0
            dch = ((piv_cap[y] if y == 1 else piv_cap[y] - piv_cap[y-1]) * piv_unit[y]).sum()
            dpv = (piv_pv[y] if y == 1 else piv_pv[y] - piv_pv[y-1]).sum()
            des = (piv_es[y] if y == 1 else piv_es[y] - piv_es[y-1]).sum()
            c_pv_es = (205.0 * dpv + 110.0 * des) * (decay ** (y - 1))
            tot += df * (b + dch + c_pv_es)
        print(f"  gamma={g:.3f}: est={tot/1000:.1f} kUSD, pub={pub_inv} kUSD, ratio={pub_inv/(tot/1000):.4f}")

# 5. Check Strategy I vs Strategy V PV+ESS+Ch+Build linear regression
# Note: we only have exact Build+Ch+PV+ESS for Strategy I; for Strategy V check rough numbers:
# Strategy V Table II: Cap = 10.4 MW / 35.8 MW / 0 MWh, Inv = 7044 kUSD
print("\n=== STRATEGY I COST COMPONENT DECOMPOSITION ===")
d_bc_y = []
d_pv_y = []
d_es_y = []
for y in range(1, 6):
    df = (1.15) ** (1 - y)
    b = piv_build[y].sum() if y == 1 else 0.0
    dch = ((piv_cap[y] if y == 1 else piv_cap[y] - piv_cap[y-1]) * piv_unit[y]).sum()
    dpv = (piv_pv[y] if y == 1 else piv_pv[y] - piv_pv[y-1]).sum()
    des = (piv_es[y] if y == 1 else piv_es[y] - piv_es[y-1]).sum()
    d_bc_y.append(df * (b + dch))
    d_pv_y.append(df * dpv)
    d_es_y.append(df * des)
    print(f"  Y{y}: DF*BC={df*(b+dch)/1000:.2f} kUSD | DF*dPV={df*dpv:.2f} kW | DF*dESS={df*des:.2f} kWh")
print(f"SUM DF*BC = {sum(d_bc_y)/1000:.2f} kUSD")
print(f"SUM DF*dPV = {sum(d_pv_y):.2f} kW")
print(f"SUM DF*dESS = {sum(d_es_y):.2f} kWh")
print(f"Published Strategy I Inv = 12180 kUSD")
print(f"Wait! What if PV+ESS+BC is in kUSD with NO BuildCost? 12180 - 1563.74 = 10616.26 kUSD")
print(f"What if PV = 190, ESS = 100? PV+ESS = {(190*sum(d_pv_y)+100*sum(d_es_y))/1000:.2f} kUSD")
print(f"What if 5yr discounted with 15% from y=1: DF*dPV={sum(d_pv_y):.2f}, *205 = {205*sum(d_pv_y)/1000:.2f}, *110 = {110*sum(d_es_y)/1000:.2f}")

# 6. Check Typical_load vs Electricity market price & carbon intensity
em = pd.read_excel(os.path.join(RAW, "Electricity market data of China Southern Power Grid.xlsx"), header=None)
ci = em.iloc[5, 2:26].to_numpy(float)
price = em.iloc[9, 2:26].to_numpy(float) # $/MWh
tl = pd.read_excel(os.path.join(RAW, "Typical_load.xlsx")).iloc[:, :4].to_numpy(float) # 24 x 4, MW!
print("\n=== PDN ENERGY & CARBON COST SANITY CHECK (NO PV, BASE LOAD IN MW) ===")
tot_e_cost = 0.0
tot_c_cost = 0.0
for y in range(1, 6):
    df = 1.15 ** (1 - y)
    load_g = 1.05 ** (y - 1)
    ch_g = 1.25 ** (y - 1)
    # 4 scenarios, each 90 days
    yr_e = 0.0
    yr_c = 0.0
    for s in range(4):
        p_mw = tl[:, s] * load_g # MW
        ch_mw = cd.sum(axis=0) / 1000.0 * ch_g # MW
        net_mw = p_mw + ch_mw
        yr_e += 90.0 * np.sum(net_mw * price) # MWh * $/MWh = $
        yr_c += 90.0 * np.sum(net_mw * 1000.0 * ci * 0.01) # kgCO2 * $/kgCO2 (block 1 = 0.01)
    tot_e_cost += df * yr_e
    tot_c_cost += df * yr_c
    print(f"  Y{y}: yr_load_E={np.sum(tl*load_g)*90:.0f} MWh | yr_ch_E={cd.sum()/1000*ch_g*360:.0f} MWh | no-PV E_cost={yr_e/1e6:.2f} M$ | no-PV C_cost(blk1)={yr_c/1e6:.2f} M$")
print(f"5-yr DISC NO-PV: E_cost={tot_e_cost/1000:.0f} kUSD (Pub S1 PDN=27055, S5 PDN=30247), C_cost(blk1)={tot_c_cost/1000:.0f} kUSD (Pub S1 C=15711, S5 C=18258)")
print("CHECK CARBON BLOCK 2 & 3!! If daily/scenario CO2 emission is:")
for y in [1, 3, 5]:
    avg_co2 = np.mean([np.sum((tl[:, s] * (1.05**(y-1)) + cd.sum(axis=0)/1000*(1.25**(y-1))) * 1000 * ci) for s in range(4)])
    print(f"  Y{y}: avg daily CO2 (no PV) = {avg_co2:,.0f} kgCO2 | blk1={0.01*avg_co2:,.0f}$ | blk2={0.02*avg_co2-1500:,.0f}$ | blk3={0.04*avg_co2-6500:,.0f}$")
    print(f"    (Note break points: 0.01*E = 0.02*E - 1500 => E=150,000 kgCO2/day; 0.02*E-1500 = 0.04*E-6500 => E=250,000 kgCO2/day!)")
