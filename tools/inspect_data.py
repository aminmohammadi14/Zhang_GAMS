import hashlib
import os
import pandas as pd
import numpy as np
import openpyxl

RAW = r"C:\Users\BamRayan\.gemini\antigravity\scratch\Zhang_GAMS\data\raw"

print("=== 1. FILE INVENTORY & SHA256 ===")
for root, _, files in os.walk(RAW):
    for f in sorted(files):
        p = os.path.join(root, f)
        rel = os.path.relpath(p, RAW)
        h = hashlib.sha256(open(p, "rb").read()).hexdigest()
        sz = os.path.getsize(p)
        print(f"{rel} | {sz} bytes | {h}")

print("\n=== 2. DISTANCE MATRIX COMPARISON ===")
dm_x = pd.read_excel(os.path.join(RAW, "Luohu_47bus_distance_matrix.xlsx"), index_col=0)
dm_c = pd.read_csv(os.path.join(RAW, "Clustering_Partition", "TN_distance_matrix.csv"), index_col=0)
Dx = dm_x.to_numpy(float)
Dc = dm_c.to_numpy(float)
print("xlsx shape:", Dx.shape, "csv shape:", Dc.shape)
print("max abs diff xlsx vs csv:", np.max(np.abs(Dx - Dc)))
print("min offdiag:", Dx[Dx > 0].min(), "max:", Dx.max(), "median offdiag:", np.median(Dx[Dx > 0]))
print("is symmetric:", np.allclose(Dx, Dx.T, atol=1e-12), "diag zero:", np.allclose(np.diag(Dx), 0))
print("index:", list(dm_x.index[:5]), "...", list(dm_x.index[-5:]))
print("sample row 1 (first 12):", Dx[0, :12].tolist())

# Test if triangle inequality holds and check scale of distance (meters vs 100m vs km)
# Note in Eq (2): tau_dist = 0.8, kappa = 350!
# Compare W(i,j) with Dx in raw units vs Dx/1000 vs Dx/10!
for scale, label in [(1.0, "raw"), (0.1, "raw/10"), (0.01, "raw/100"), (0.001, "raw/1000")]:
    d = Dx * scale
    W = np.where(np.eye(47) == 0, (1.0 + d / 0.8) ** (-1.8) * np.exp(-d / 350.0), 0.0)
    print(f"W scale={label:8s}: min_offdiag={W[W>0].min():.4e}, median={np.median(W[W>0]):.4e}, max={W.max():.4e}, row_sum_mean={W.sum(axis=1).mean():.4f}")

print("\n=== 3. EXPECTED CHARGING DEMAND ===")
cd = pd.read_excel(os.path.join(RAW, "Expected_charging_demand.xlsx"), index_col=0)
print("shape:", cd.shape)
print("total daily kWh (sum all nodes, 24h):", cd.to_numpy(float).sum())
print("min/max cell:", cd.to_numpy(float).min(), cd.to_numpy(float).max())
print("hourly totals (kW):", [round(x, 2) for x in cd.sum(axis=0).tolist()])
print("node daily totals (top 10):")
nd = cd.sum(axis=1).sort_values(ascending=False)
for n, v in nd.head(10).items():
    print(f"  node {n}: {v:.2f} kWh/day")
print("candidate nodes daily totals:")
cands = [2, 6, 8, 13, 15, 18, 21, 24, 27, 35, 37, 41, 43]
for n in cands:
    print(f"  node {n:2d}: {cd.loc[n].sum():.2f} kWh/day (peak {cd.loc[n].max():.2f} kW)")

print("\n=== 4. TYPICAL LOAD ===")
tl = pd.read_excel(os.path.join(RAW, "Typical_load.xlsx"))
for col in ["type1", "type2", "type3", "type4"]:
    s = tl[col]
    print(f"{col}: min={s.min():.4f}, max={s.max():.4f}, mean={s.mean():.4f}, sum={s.sum():.4f}")
print("link:", tl["link"].dropna().tolist())

print("\n=== 5. IEEE 69-BUS ===")
ie = pd.read_excel(os.path.join(RAW, "ieee69bus.xlsx"))
print("branches:", len(ie))
print("total P_kW:", ie["P_kW"].sum(), "total Q_kVAR:", ie["Q_kVAR"].sum())
print("R_pu min/max:", ie["R_pu"].min(), ie["R_pu"].max(), "X_pu min/max:", ie["X_pu"].min(), ie["X_pu"].max())
# Check if R_pu/X_pu are actually Ohms! Standard IEEE 69-bus at 12.66 kV has Z_base = 12.66^2 / 10 = 16.02756 Ohm or / 1 = 160.2756 Ohm
# Standard IEEE 69-bus line 6-7 has R = 0.3810 Ohm, X = 0.1941 Ohm!
print("WAIT CHECK UNITS: line 5-6 R=", ie.loc[4, "R_pu"], "X=", ie.loc[4, "X_pu"])
print("line 6-7 R=", ie.loc[5, "R_pu"], "X=", ie.loc[5, "X_pu"])
print("line 56-57 R=", ie.loc[55, "R_pu"], "X=", ie.loc[55, "X_pu"])
print("If Z_base = 12.66^2 / 1 MVA = 160.2756 Ohm, max I^2*R drop check at 3.8 MW peak:")
P_tot_MW = ie["P_kW"].sum() / 1000.0
Q_tot_MVAR = ie["Q_kVAR"].sum() / 1000.0
print(f"  IEEE 69-bus sum P={P_tot_MW:.4f} MW, Q={Q_tot_MVAR:.4f} MVAr")

# Check tree topology
from_b = set(ie["From_Bus"])
to_b = set(ie["To_Bus"])
print("all buses count:", len(from_b | to_b), "roots:", from_b - to_b)
print("duplicate To_Bus:", ie["To_Bus"].duplicated().sum())

print("\n=== 6. EVCS_ycs_cost_detailed.xlsx ===")
ec = pd.read_excel(os.path.join(RAW, "EVCS_ycs_cost_detailed.xlsx"))
print("Build_Cost min/max:", ec["Build_Cost"].min(), ec["Build_Cost"].max())
print("Unit_Cost_per_kW (Y1) min/max:", ec[ec["Year"]==1]["Unit_Cost_per_kW"].min(), ec[ec["Year"]==1]["Unit_Cost_per_kW"].max())
for y in sorted(ec["Year"].unique()):
    sub = ec[ec["Year"]==y]
    print(f"  Y{y}: sum_EVCS_cap={sub['EVCS_Capacity_kW'].sum():.6f} kW, min_cap={sub['EVCS_Capacity_kW'].min():.4f}, max_cap={sub['EVCS_Capacity_kW'].max():.4f}")
# Check ratio of Unit_Cost_per_kW across years
piv = ec.pivot(index="node", columns="Year", values="Unit_Cost_per_kW")
for y in [2, 3, 4, 5]:
    r = piv[y] / piv[y-1]
    print(f"  Unit_Cost ratio Y{y}/Y{y-1}: min={r.min():.8f}, max={r.max():.8f}")
# Compute Build cost + capacity expansion cost from Excel directly!
piv_cap = ec.pivot(index="node", columns="Year", values="EVCS_Capacity_kW")
piv_build = ec.pivot(index="node", columns="Year", values="Build_Cost")
piv_unit = ec.pivot(index="node", columns="Year", values="Unit_Cost_per_kW")
print("\nCharger+Build cost from Excel (discounted with 15%):")
tot_disc = 0.0
tot_undisc = 0.0
for y in [1, 2, 3, 4, 5]:
    df = (1.0 + 0.15) ** (1 - y)
    b = piv_build[y].sum() if y == 1 else 0.0
    dcap = piv_cap[y] if y == 1 else (piv_cap[y] - piv_cap[y-1])
    c = (dcap * piv_unit[y]).sum()
    tot_disc += df * (b + c)
    tot_undisc += (b + c)
    print(f"  Y{y}: DF={df:.6f}, Build={b:.2f}, dCap_cost={c:.2f}, sum={b+c:.2f}, disc={df*(b+c):.2f}")
print(f"  TOTAL charger+build: undisc={tot_undisc:.2f} USD, disc={tot_disc:.2f} USD ({tot_disc/1000:.2f} kUSD)")

print("\n=== 7. Cap_pv_cap_ess_detailed.xlsx ===")
cp = pd.read_excel(os.path.join(RAW, "Cap_pv_cap_ess_detailed.xlsx"))
print("buses:", sorted(cp["bus"].unique()))
for y in sorted(cp["year"].unique()):
    sub = cp[cp["year"]==y]
    print(f"  Y{y}: sum_pv={sub['cap_pv(kW)'].sum():.6f} kW, sum_ess={sub['cap_es(kWh)'].sum():.6f} kWh")
piv_pv = cp.pivot(index="bus", columns="year", values="cap_pv(kW)")
piv_es = cp.pivot(index="bus", columns="year", values="cap_es(kWh)")
print("Max annual PV addition (kW):")
for y in [1,2,3,4,5]:
    dpv = piv_pv[y] if y==1 else piv_pv[y]-piv_pv[y-1]
    des = piv_es[y] if y==1 else piv_es[y]-piv_es[y-1]
    print(f"  Y{y}: dPV min/max = {dpv.min():.2f}/{dpv.max():.2f} (sum {dpv.sum():.2f}), dESS min/max = {des.min():.2f}/{des.max():.2f} (sum {des.sum():.2f})")
# Estimate PV+ESS cost at range midpoints (205 $/kW, 110 $/kWh) with and without 0.9^(y-1)
for dec in [1.0, 0.9]:
    pv_es_disc = 0.0
    for y in [1,2,3,4,5]:
        df = (1.0 + 0.15) ** (1 - y)
        dpv = (piv_pv[y] if y==1 else piv_pv[y]-piv_pv[y-1]).sum()
        des = (piv_es[y] if y==1 else piv_es[y]-piv_es[y-1]).sum()
        pv_es_disc += df * (dec**(y-1)) * (205*dpv + 110*des)
    print(f"  Est PV+ESS disc (midpoint, dec={dec}): {pv_es_disc/1000:.2f} kUSD -> Total Inv est = {(tot_disc+pv_es_disc)/1000:.2f} kUSD (Published Strategy I Inv = 12180 kUSD)")

print("\n=== 8. EVCS_scalability_test_detailed.xlsx ===")
sc = pd.read_excel(os.path.join(RAW, "EVCS_scalability_test_detailed.xlsx"))
for y in sorted(sc["Year"].unique()):
    sub = sc[(sc["Year"]==y) & (sc["Selected_Site"]==1)]
    print(f"  Y{y}: n={len(sub)}, sum_cap={sub['EVCS_Capacity_kW'].sum():.4f}, nodes={list(sub['node'])}")

print("\n=== 9. CLUSTER SUMMARY ===")
cs = pd.read_excel(os.path.join(RAW, "Clustering_Partition", "cluster_summary.xlsx"))
print(cs.to_string(index=False))
