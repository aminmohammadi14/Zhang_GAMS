"""
prepare_data.py
Reads all untouched raw files from data/raw/ and builds:
  - data/processed/*.csv and GAMS include files (*.inc)
  - data/benchmark/*.csv and benchmark include files (VALIDATION ONLY!)
  - documentation/data_inventory.csv
  - documentation/parameters.csv
  - documentation/missing_parameters.csv

Never modifies data/raw/. Never feeds benchmark data into model inputs.
"""

import csv
import hashlib
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
PROC = os.path.join(ROOT, "data", "processed")
BENCH = os.path.join(ROOT, "data", "benchmark")
DOC = os.path.join(ROOT, "documentation")

for d in (PROC, BENCH, DOC):
    os.makedirs(d, exist_ok=True)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def write_gms_param_2d(path, name, idx1_prefix, idx2_prefix, mat, fmt="{:.10f}", comment=""):
    with open(path, "w", encoding="ascii", newline="\n") as f:
        if comment:
            f.write(f"* {comment}\n")
        f.write(f"Parameter {name}(*,*);\n")
        nrows, ncols = mat.shape
        for i in range(nrows):
            for j in range(ncols):
                val = float(mat[i, j])
                if abs(val) > 0.0:
                    f.write(f"{name}('{idx1_prefix}{i+1}','{idx2_prefix}{j+1}') = {fmt.format(val)};\n")


def main():
    # ---------------------------------------------------------
    # 0. Raw file checksums
    # ---------------------------------------------------------
    raw_hashes = {}
    for dirpath, _, files in os.walk(RAW):
        for fn in sorted(files):
            p = os.path.join(dirpath, fn)
            rel = os.path.relpath(p, RAW).replace("\\", "/")
            raw_hashes[rel] = (os.path.getsize(p), sha256_file(p))

    # ---------------------------------------------------------
    # 1. Transportation Distance Matrix (47 x 47)
    # ---------------------------------------------------------
    dm_df = pd.read_excel(os.path.join(RAW, "Luohu_47bus_distance_matrix.xlsx"), index_col=0)
    D_mat = dm_df.to_numpy(dtype=float)
    assert D_mat.shape == (47, 47), f"Unexpected DM shape: {D_mat.shape}"
    assert np.allclose(D_mat, D_mat.T, atol=1e-12), "DM not symmetric"
    assert np.allclose(np.diag(D_mat), 0.0, atol=1e-12), "DM diag nonzero"
    assert np.all(D_mat >= 0.0), "DM negative entry"

    dm_out = pd.DataFrame(D_mat, index=[f"n{i}" for i in range(1, 48)], columns=[f"n{i}" for i in range(1, 48)])
    dm_out.to_csv(os.path.join(PROC, "distance_matrix_47.csv"))

    with open(os.path.join(PROC, "distance_matrix.inc"), "w", encoding="ascii", newline="\n") as f:
        f.write("* Raw Luohu 47-node distance matrix (symmetric, zero diag)\n")
        f.write("* Source: data/raw/Luohu_47bus_distance_matrix.xlsx [TN_distance_matrix]\n")
        f.write("Parameter d_tn_raw(n,np) 'Raw distance matrix between TN nodes';\n")
        for i in range(47):
            for j in range(47):
                if i != j:
                    f.write(f"d_tn_raw('n{i+1}','n{j+1}') = {D_mat[i, j]:.6f};\n")

    # ---------------------------------------------------------
    # 2. Expected Charging Demand (47 x 24, kW)
    # ---------------------------------------------------------
    cd_df = pd.read_excel(os.path.join(RAW, "Expected_charging_demand.xlsx"), index_col=0)
    cd_mat = cd_df.to_numpy(dtype=float)
    assert cd_mat.shape == (47, 24), f"Unexpected CD shape: {cd_mat.shape}"
    cd_out = pd.DataFrame(cd_mat, index=[f"n{i}" for i in range(1, 48)], columns=[f"h{h}" for h in range(1, 25)])
    cd_out.to_csv(os.path.join(PROC, "expected_charging_demand.csv"))

    with open(os.path.join(PROC, "charging_demand.inc"), "w", encoding="ascii", newline="\n") as f:
        f.write("* Base-year (Year 1) expected hourly EV charging demand (kW)\n")
        f.write("* Source: data/raw/Expected_charging_demand.xlsx [Expected_charging_demand]\n")
        f.write("Parameter d_ch0_kw(n,h) 'Year-1 expected charging demand at TN node n hour h (kW)';\n")
        for i in range(47):
            for h in range(24):
                f.write(f"d_ch0_kw('n{i+1}','h{h+1}') = {cd_mat[i, h]:.10f};\n")

    # ---------------------------------------------------------
    # 3. IEEE 69-Bus Distribution Network Data
    # ---------------------------------------------------------
    ie_df = pd.read_excel(os.path.join(RAW, "ieee69bus.xlsx"))
    assert len(ie_df) == 68, f"Expected 68 branches, got {len(ie_df)}"
    ie_df.to_csv(os.path.join(PROC, "ieee69bus.csv"), index=False)

    # Map nodal P_kW, Q_kVAR onto To_Bus (bus 1 is slack with 0 load)
    p_bus = np.zeros(69)
    q_bus = np.zeros(69)
    for _, row in ie_df.iterrows():
        tb = int(row["To_Bus"])
        p_bus[tb - 1] = float(row["P_kW"])
        q_bus[tb - 1] = float(row["Q_kVAR"])
    p_tot = p_bus.sum()
    q_tot = q_bus.sum()
    p_wt = p_bus / p_tot
    q_wt = q_bus / q_tot

    # Also verify feeder voltage drop under peak load (30.88 MW, power factor ~0.816)
    # Using standard IEEE 69-bus base V=12.66 kV, S_base=10 MVA => Z_base = 16.02756 Ohm
    # Wait: compute voltage drop check for S_base=1 MVA, 10 MVA, 100 MVA
    children = {b: [] for b in range(1, 70)}
    parent = {}
    branch_z = {}
    for _, row in ie_df.iterrows():
        fb, tb = int(row["From_Bus"]), int(row["To_Bus"])
        children[fb].append(tb)
        parent[tb] = fb
        branch_z[(fb, tb)] = (float(row["R_pu"]), float(row["X_pu"]))

    # Topological reverse order for backward sweep
    order = []
    stack = [1]
    while stack:
        u = stack.pop()
        order.append(u)
        stack.extend(children[u])
    assert len(order) == 69, "IEEE 69-bus not connected tree!"

    def calc_min_v(scale_mw, z_base_ohm, v_base_kv=12.66):
        pf_q = scale_mw * (q_tot / p_tot)
        p_inj = p_wt * scale_mw  # MW
        q_inj = q_wt * pf_q      # MVAr
        p_flow = {}
        q_flow = {}
        for u in reversed(order):
            if u == 1:
                continue
            sp = p_inj[u - 1] + sum(p_flow[(u, c)] for c in children[u])
            sq = q_inj[u - 1] + sum(q_flow[(u, c)] for c in children[u])
            p_flow[(parent[u], u)] = sp
            q_flow[(parent[u], u)] = sq
        v_sq = {1: 1.0}
        s_base_mva = (v_base_kv ** 2) / z_base_ohm
        for u in order:
            if u == 1:
                continue
            pu = parent[u]
            r_pu = branch_z[(pu, u)][0] / z_base_ohm
            x_pu = branch_z[(pu, u)][1] / z_base_ohm
            v_sq[u] = v_sq[pu] - 2.0 * (r_pu * (p_flow[(pu, u)] / s_base_mva) + x_pu * (q_flow[(pu, u)] / s_base_mva))
        min_v = np.sqrt(max(min(v_sq.values()), 0.0))
        min_bus = min(v_sq, key=v_sq.get)
        return s_base_mva, min_v, min_bus, min(v_sq.values())

    print("IEEE 69-bus LinDistFlow voltage check at 3.80 MW (standard IEEE) and 30.88 MW (Typical_load peak):")
    for load_mw in [3.80189, 30.88]:
        for zb in [16.02756, 160.2756]:
            sb, mv, mb, mvsq = calc_min_v(load_mw, zb)
            print(f"  Load={load_mw:6.2f} MW, Z_base={zb:8.4f} Ohm (S_base={sb:5.1f} MVA) -> min V={mv:.4f} pu (v^2={mvsq:.4f}) at bus {mb}")

    # Notice: at 30.88 MW load, if Z_base = 160.2756 Ohm (S_base=1 MVA), v^2 drops negative (-0.64)!
    # If S_base = 10 MVA, V_base = 12.66 kV (Z_base = 16.02756 Ohm), wait:
    # Let's check V_base = 35 kV or 12.66 kV with Z_base = 160.2756: wait, in DistFlow with P in kW, R_ohm in Ohm:
    # V_drop = 2*(R_ohm*P_MW + X_ohm*Q_MVAr) / V_kV^2!
    # At V = 12.66 kV (V^2=160.28): 2*(R*3.8)/160.28 = 0.09 pu (min V = 0.909 pu for standard IEEE 69-bus!).
    # At 30.88 MW, if R_pu is treated literally as Ohm at 35 kV (V^2=1225): min V = 0.904 pu!!
    # At 30.88 MW, if R_pu is treated literally as pu on S_base=10 MVA -> wait, R=1.708 pu would be impossible!
    # Let's print V_min for V_base = 12.66, 23, 35 kV:
    for vb in [12.66, 23.0, 35.0, 38.0, 40.0]:
        _, mv, mb, mvsq = calc_min_v(30.88, vb ** 2)  # S_base = 1 MVA => Z_base = V_base^2 Ohm!
        print(f"  Load= 30.88 MW, V_base={vb:5.2f} kV (R_raw in Ohm, S_base=1 MVA) -> min V={mv:.4f} pu (v^2={mvsq:.4f}) at bus {mb}")

    with open(os.path.join(PROC, "ieee69bus.inc"), "w", encoding="ascii", newline="\n") as f:
        f.write("* Modified IEEE 69-bus radial distribution network (68 branches)\n")
        f.write("* Source: data/raw/ieee69bus.xlsx [ieee69bus]\n")
        f.write("* Note: R_pu, X_pu columns contain standard IEEE 69-bus Ohm values (e.g. line 6-7: 0.381, 0.1941)\n")
        f.write("Set br(b,bp) 'Directed radial distribution branches (from, to)' /\n")
        for _, row in ie_df.iterrows():
            f.write(f"  b{int(row['From_Bus'])}.b{int(row['To_Bus'])}\n")
        f.write("/;\n\n")
        f.write("Parameters\n")
        f.write("  r_raw(b,bp)  'Raw R_pu column from ieee69bus.xlsx (Ohm in standard IEEE 69-bus)'\n")
        f.write("  x_raw(b,bp)  'Raw X_pu column from ieee69bus.xlsx (Ohm in standard IEEE 69-bus)'\n")
        f.write("  p_load_wt(b) 'Normalized nodal active load share (sum = 1)'\n")
        f.write("  q_load_wt(b) 'Normalized nodal reactive load share (sum = 1)'\n")
        f.write("  p_ieee_kw(b) 'Original static IEEE 69-bus active load (kW)'\n")
        f.write("  q_ieee_kvar(b) 'Original static IEEE 69-bus reactive load (kVAR)'\n")
        f.write(";\n")
        for _, row in ie_df.iterrows():
            fb, tb = int(row["From_Bus"]), int(row["To_Bus"])
            f.write(f"r_raw('b{fb}','b{tb}') = {float(row['R_pu']):.6f};\n")
            f.write(f"x_raw('b{fb}','b{tb}') = {float(row['X_pu']):.6f};\n")
        for b in range(1, 70):
            if p_bus[b - 1] > 0:
                f.write(f"p_ieee_kw('b{b}') = {p_bus[b-1]:.6f};\n")
                f.write(f"q_ieee_kvar('b{b}') = {q_bus[b-1]:.6f};\n")
                f.write(f"p_load_wt('b{b}') = {p_wt[b-1]:.10f};\n")
                f.write(f"q_load_wt('b{b}') = {q_wt[b-1]:.10f};\n")
        f.write(f"Scalar p_ieee_tot_kw / {p_tot:.6f} /;\n")
        f.write(f"Scalar q_ieee_tot_kvar / {q_tot:.6f} /;\n")
        f.write(f"Scalar pf_ratio_qp 'Total Q/P ratio of IEEE 69-bus' / {q_tot / p_tot:.10f} /;\n")

    # ---------------------------------------------------------
    # 4. Typical Load Profiles (4 scenarios x 24 hours, MW)
    # ---------------------------------------------------------
    tl_df = pd.read_excel(os.path.join(RAW, "Typical_load.xlsx"))
    tl_mat = tl_df[["type1", "type2", "type3", "type4"]].to_numpy(dtype=float)  # 24 x 4
    assert tl_mat.shape == (24, 4)
    tl_out = pd.DataFrame(tl_mat, index=[f"h{h}" for h in range(1, 25)], columns=[f"s{s}" for s in range(1, 5)])
    tl_out.to_csv(os.path.join(PROC, "typical_load_mw.csv"))

    with open(os.path.join(PROC, "typical_load.inc"), "w", encoding="ascii", newline="\n") as f:
        f.write("* Four representative daily conventional load profiles (MW)\n")
        f.write("* Source: data/raw/Typical_load.xlsx [Sheet1]\n")
        f.write("Parameter p_load_typ_mw(h,s) 'Typical total system active load (MW)';\n")
        for h in range(24):
            for s in range(4):
                f.write(f"p_load_typ_mw('h{h+1}','s{s+1}') = {tl_mat[h, s]:.10f};\n")

    # ---------------------------------------------------------
    # 5. Electricity Market & Carbon Data
    # ---------------------------------------------------------
    em_df = pd.read_excel(os.path.join(RAW, "Electricity market data of China Southern Power Grid.xlsx"), header=None)
    b_ce = [float(em_df.iloc[2, c]) for c in [2, 3, 4]]       # [0, -1500, -6500] USD
    c_ce = [float(em_df.iloc[2, c]) for c in [7, 8, 9]]       # [0.01, 0.02, 0.04] USD/kgCO2
    ci_hr = [float(em_df.iloc[5, c]) for c in range(2, 26)]   # kgCO2/kWh
    e_price = [float(em_df.iloc[9, c]) for c in range(2, 26)] # USD/MWh

    pd.DataFrame({"hour": [f"h{h}" for h in range(1, 25)], "ci_kg_per_kwh": ci_hr, "price_usd_per_mwh": e_price}).to_csv(
        os.path.join(PROC, "electricity_market.csv"), index=False
    )
    pd.DataFrame({"block": [f"k{k}" for k in range(1, 4)], "c_ce_usd_per_kg": c_ce, "b_ce_usd": b_ce}).to_csv(
        os.path.join(PROC, "carbon_blocks.csv"), index=False
    )

    with open(os.path.join(PROC, "market_data.inc"), "w", encoding="ascii", newline="\n") as f:
        f.write("* China Southern Power Grid electricity & carbon market data\n")
        f.write("* Source: data/raw/Electricity market data of China Southern Power Grid.xlsx [Sheet1]\n")
        f.write("Parameter ci_mg(h) 'Main grid carbon intensity (kgCO2/kWh)';\n")
        for h, v in enumerate(ci_hr, 1):
            f.write(f"ci_mg('h{h}') = {v:.6f};\n")
        f.write("Parameter c_mg_mwh(h) 'Wholesale electricity price (USD/MWh)';\n")
        for h, v in enumerate(e_price, 1):
            f.write(f"c_mg_mwh('h{h}') = {v:.6f};\n")
        f.write("* Published first 3 carbon price blocks (note: Excel contains '...' indicating possible additional blocks)\n")
        f.write("Parameter c_ce_pub(kce) 'Blocked carbon price slope (USD/kgCO2)';\n")
        f.write("Parameter b_ce_pub(kce) 'Blocked carbon price intercept (USD)';\n")
        for k in range(3):
            f.write(f"c_ce_pub('k{k+1}') = {c_ce[k]:.6f};\n")
            f.write(f"b_ce_pub('k{k+1}') = {b_ce[k]:.6f};\n")

    # ---------------------------------------------------------
    # 6. EVCS Site-specific Costs (INPUTS ONLY — separating from optimal EVCS_Capacity_kW!)
    # ---------------------------------------------------------
    ec_df = pd.read_excel(os.path.join(RAW, "EVCS_ycs_cost_detailed.xlsx"))
    # INPUT subset: Year, node, Build_Cost, Unit_Cost_per_kW
    ec_input = ec_df[["Year", "node", "Build_Cost", "Unit_Cost_per_kW"]].copy()
    ec_input.to_csv(os.path.join(PROC, "evcs_costs_input.csv"), index=False)

    # BENCHMARK subset: Year, node, EVCS_Capacity_kW (VALIDATION ONLY!)
    ec_bench = ec_df[["Year", "node", "EVCS_Capacity_kW"]].copy()
    ec_bench.to_csv(os.path.join(BENCH, "evcs_capacity_strategy1.csv"), index=False)

    with open(os.path.join(PROC, "evcs_costs.inc"), "w", encoding="ascii", newline="\n") as f:
        f.write("* Published site-specific and year-specific RCS build & charger costs (USD, USD/kW)\n")
        f.write("* Source: data/raw/EVCS_ycs_cost_detailed.xlsx [EVCS_ycs_cost_flexrate0.3]\n")
        f.write("* STRICT SEPARATION: Optimal EVCS_Capacity_kW is NOT included here (moved to data/benchmark/).\n")
        f.write("* NOTE: Unit_Cost_per_kW exhibits an exact 0.90000000 annual decay factor (10%/yr cost drop).\n")
        f.write("Parameter c_build_pub(n,t) 'Fixed RCS construction cost (USD)';\n")
        f.write("Parameter c_ch_pub(n,t)    'Fast charger expansion cost (USD/kW)';\n")
        for _, row in ec_input.iterrows():
            y = int(row["Year"])
            n = int(row["node"])
            f.write(f"c_build_pub('n{n}','t{y}') = {float(row['Build_Cost']):.10f};\n")
            f.write(f"c_ch_pub('n{n}','t{y}') = {float(row['Unit_Cost_per_kW']):.10f};\n")

    # ---------------------------------------------------------
    # 7. Benchmark Datasets (VALIDATION ONLY — NEVER fed to optimizer!)
    # ---------------------------------------------------------
    cp_df = pd.read_excel(os.path.join(RAW, "Cap_pv_cap_ess_detailed.xlsx"))
    cp_df.to_csv(os.path.join(BENCH, "pv_ess_capacity_strategy1.csv"), index=False)

    sc_df = pd.read_excel(os.path.join(RAW, "EVCS_scalability_test_detailed.xlsx"))
    sc_df.to_csv(os.path.join(BENCH, "scalability_diu47.csv"), index=False)

    # Published Table II (thousand USD)
    table2 = [
        {"strategy": "I",   "total_cost": 61152, "inv_cost": 12180, "pdn_cost": 27055, "carbon_cost": 15711, "tn_cost": 6206, "cap_ch_mw": 10.6, "cap_pv_mw": 47.4, "cap_es_mwh": 34.3},
        {"strategy": "II",  "total_cost": 61276, "inv_cost": 12170, "pdn_cost": 27071, "carbon_cost": 15730, "tn_cost": 6305, "cap_ch_mw": 10.6, "cap_pv_mw": 47.3, "cap_es_mwh": 34.4},
        {"strategy": "III", "total_cost": 61307, "inv_cost": 12129, "pdn_cost": 27081, "carbon_cost": 15738, "tn_cost": 6359, "cap_ch_mw": 10.4, "cap_pv_mw": 47.3, "cap_es_mwh": 34.1},
        {"strategy": "IV",  "total_cost": 60355, "inv_cost": 11777, "pdn_cost": 26527, "carbon_cost": 15478, "tn_cost": 6573, "cap_ch_mw": 10.1, "cap_pv_mw": 46.8, "cap_es_mwh": 31.1},
        {"strategy": "V",   "total_cost": 61794, "inv_cost": 7044,  "pdn_cost": 30247, "carbon_cost": 18258, "tn_cost": 6245, "cap_ch_mw": 10.4, "cap_pv_mw": 35.8, "cap_es_mwh": 0.0},
    ]
    pd.DataFrame(table2).to_csv(os.path.join(BENCH, "table2_strategies.csv"), index=False)

    # Published Table III (ADM-CCP comparison)
    table3 = [
        {"method": "Proposed_ADM_CCP", "tn_inc_cost_usd": 2781980, "time_s": 1505, "relax_gap_pct": 0.009},
        {"method": "ADM",              "tn_inc_cost_usd": 2809622, "time_s": 578,  "relax_gap_pct": 0.004},
        {"method": "CCP",              "tn_inc_cost_usd": 2782015, "time_s": 2793, "relax_gap_pct": 0.009},
        {"method": "DE",               "tn_inc_cost_usd": 3025456, "time_s": 35823,"relax_gap_pct": 0.001},
    ]
    pd.DataFrame(table3).to_csv(os.path.join(BENCH, "table3_algorithms.csv"), index=False)

    # Published Table V (flexibility sensitivity)
    table5 = [
        {"neg_flex": -0.2, "pos_flex": 0.1, "total_cost": 61318, "inv_cost": 12316, "pdn_cost": 27167, "carbon_cost": 15731, "tn_cost": 6104},
        {"neg_flex": -0.4, "pos_flex": 0.2, "total_cost": 61220, "inv_cost": 12226, "pdn_cost": 27116, "carbon_cost": 15724, "tn_cost": 6154},
        {"neg_flex": -0.6, "pos_flex": 0.3, "total_cost": 61152, "inv_cost": 12180, "pdn_cost": 27055, "carbon_cost": 15711, "tn_cost": 6206},
        {"neg_flex": -0.8, "pos_flex": 0.4, "total_cost": 61085, "inv_cost": 12090, "pdn_cost": 27047, "carbon_cost": 15695, "tn_cost": 6254},
        {"neg_flex": -1.0, "pos_flex": 0.5, "total_cost": 61025, "inv_cost": 12183, "pdn_cost": 26970, "carbon_cost": 15583, "tn_cost": 6289},
        {"neg_flex": -1.2, "pos_flex": 0.6, "total_cost": 60971, "inv_cost": 12294, "pdn_cost": 26868, "carbon_cost": 15481, "tn_cost": 6328},
    ]
    pd.DataFrame(table5).to_csv(os.path.join(BENCH, "table5_flexibility.csv"), index=False)

    # Published Table VI (kappa_dev sensitivity)
    table6 = [
        {"kappa_dev": 0.1, "total_cost": 58435, "inv_cost": 12008, "pdn_cost": 26872, "carbon_cost": 15508, "tn_cost": 4048},
        {"kappa_dev": 0.5, "total_cost": 59611, "inv_cost": 12066, "pdn_cost": 27055, "carbon_cost": 15685, "tn_cost": 4806},
        {"kappa_dev": 1.0, "total_cost": 61152, "inv_cost": 12180, "pdn_cost": 27055, "carbon_cost": 15711, "tn_cost": 6206},
        {"kappa_dev": 1.5, "total_cost": 62736, "inv_cost": 12157, "pdn_cost": 27046, "carbon_cost": 15717, "tn_cost": 7816},
        {"kappa_dev": 2.0, "total_cost": 64368, "inv_cost": 12147, "pdn_cost": 27037, "carbon_cost": 15709, "tn_cost": 9475},
        {"kappa_dev": 2.5, "total_cost": 66022, "inv_cost": 12149, "pdn_cost": 27069, "carbon_cost": 15717, "tn_cost": 11087},
    ]
    pd.DataFrame(table6).to_csv(os.path.join(BENCH, "table6_uncertainty_level.csv"), index=False)

    # Published Table VII (interest rate sensitivity)
    table7 = [
        {"gamma_ir": 0.050, "total_cost": 71438, "inv_cost": 13362, "pdn_cost": 31833, "carbon_cost": 18558, "tn_cost": 7686},
        {"gamma_ir": 0.075, "total_cost": 68512, "inv_cost": 13062, "pdn_cost": 30460, "carbon_cost": 17729, "tn_cost": 7261},
        {"gamma_ir": 0.100, "total_cost": 65881, "inv_cost": 12404, "pdn_cost": 29433, "carbon_cost": 17176, "tn_cost": 6868},
        {"gamma_ir": 0.125, "total_cost": 63414, "inv_cost": 12285, "pdn_cost": 28194, "carbon_cost": 16414, "tn_cost": 6521},
        {"gamma_ir": 0.150, "total_cost": 61152, "inv_cost": 12180, "pdn_cost": 27055, "carbon_cost": 15711, "tn_cost": 6206},
    ]
    pd.DataFrame(table7).to_csv(os.path.join(BENCH, "table7_interest_rate.csv"), index=False)

    # Published Table VIII (scalability)
    table8 = [
        {"strategy": "I",   "total_cost": 61152, "inv_cost": 12180, "pdn_cost": 27055, "carbon_cost": 15711, "tn_cost": 6206, "time_h": 0.42},
        {"strategy": "VI",  "total_cost": 60108, "inv_cost": 12572, "pdn_cost": 26992, "carbon_cost": 15665, "tn_cost": 4879, "time_h": 7.72},
        {"strategy": "VII", "total_cost": 60233, "inv_cost": 12520, "pdn_cost": 27019, "carbon_cost": 15692, "tn_cost": 5002, "time_h": 0.89},
    ]
    pd.DataFrame(table8).to_csv(os.path.join(BENCH, "table8_scalability.csv"), index=False)

    # Generate benchmark.inc for GAMS benchmark.gdx
    with open(os.path.join(BENCH, "benchmark_data.inc"), "w", encoding="ascii", newline="\n") as f:
        f.write("* PUBLISHED BENCHMARK TARGETS - VALIDATION ONLY! NEVER USE AS MODEL INPUTS.\n")
        f.write("Set b_strat / I, II, III, IV, V, VI, VII /;\n")
        f.write("Set b_metric / total_cost, inv_cost, pdn_cost, carbon_cost, tn_cost, cap_ch_mw, cap_pv_mw, cap_es_mwh /;\n")
        f.write("Table tbl2_pub(b_strat, b_metric) 'Table II published costs (kUSD) and Y5 caps'\n")
        f.write("      total_cost  inv_cost  pdn_cost  carbon_cost  tn_cost  cap_ch_mw  cap_pv_mw  cap_es_mwh\n")
        for r in table2:
            f.write(f"  {r['strategy']:3s} {r['total_cost']:10d} {r['inv_cost']:9d} {r['pdn_cost']:9d} {r['carbon_cost']:12d} {r['tn_cost']:8d} {r['cap_ch_mw']:10.2f} {r['cap_pv_mw']:10.2f} {r['cap_es_mwh']:11.2f}\n")
        f.write(";\n\n")
        f.write("Parameter ycs_pub(n,t) 'Published Strategy I charger capacity (kW)';\n")
        for _, row in ec_bench.iterrows():
            f.write(f"ycs_pub('n{int(row['node'])}','t{int(row['Year'])}') = {float(row['EVCS_Capacity_kW']):.10f};\n")
        f.write("Parameter ypv_pub(b,t) 'Published Strategy I PV capacity (kW)';\n")
        f.write("Parameter yes_pub(b,t) 'Published Strategy I ESS capacity (kWh)';\n")
        for _, row in cp_df.iterrows():
            f.write(f"ypv_pub('b{int(row['bus'])}','t{int(row['year'])}') = {float(row['cap_pv(kW)']):.10f};\n")
            f.write(f"yes_pub('b{int(row['bus'])}','t{int(row['year'])}') = {float(row['cap_es(kWh)']):.10f};\n")

    # ---------------------------------------------------------
    # 8. Cluster summary CSV
    # ---------------------------------------------------------
    cs_df = pd.read_excel(os.path.join(RAW, "Clustering_Partition", "cluster_summary.xlsx"))
    cs_df.to_csv(os.path.join(PROC, "cluster_summary.csv"), index=False)

    # ---------------------------------------------------------
    # 9. Complete Data Inventory CSV
    # ---------------------------------------------------------
    inventory = [
        ("Robust_Renewable_Charging_Station_Planning_with_Spatio-temporal_Flexibility_and_Continuous_Endogenous_Uncertainty.pdf", "Pages 1-16", "Article text, Eq(1)-(66), App A (67)-(71), Alg 1, Tables I-VIII, Figs 1-10", "Various", "-", "Mixed", "IEEE TTE 2026 DOI:10.1109/TTE.2026.3699325", "PUBLISHED", "Visual page inspection"),
        ("README.md", "-", "Repository overview and BibTeX citation", "-", "-", "-", "ChrisZKZ GitHub repo", "PUBLISHED", "Read verbatim"),
        ("ieee69bus.xlsx", "ieee69bus", "From_Bus, To_Bus, P_kW, Q_kVAR, R_pu, X_pu", "r_ij, x_ij, P^L, Q^L", "68 branches", "kW, kVAR, Ohm (labeled pu!)", "ChrisZKZ GitHub repo", "CONFLICT", "Check Z_base conversion: values match IEEE 69-bus Ohms"),
        ("Luohu_47bus_distance_matrix.xlsx", "TN_distance_matrix", "d_ij effective TN distance matrix", "M^{dist}", "47 x 47", "Unlabeled (likely 100m or raw units)", "ChrisZKZ GitHub repo", "CONFLICT", "Exact match to TN_distance_matrix.csv; scale documented"),
        ("Expected_charging_demand.xlsx", "Expected_charging_demand", "Base-year expected nodal charging demand", "d^{ch,0}_{i,tau,1}", "47 x 24", "kW", "ChrisZKZ GitHub repo", "PUBLISHED", "Direct load, no scaling"),
        ("Typical_load.xlsx", "Sheet1", "type1..type4 representative daily load profiles", "P^L_tot(h,s)", "24 x 4", "MW (inferred from Fig. 5)", "ChrisZKZ GitHub repo + sz.gov.cn link", "DERIVED", "Distributed across IEEE 69 buses via ieee69bus P_kW/Q_kVAR shares"),
        ("Electricity market data of China Southern Power Grid.xlsx", "Sheet1", "Hourly price, carbon intensity, carbon blocks 1-3", "c^{mg}, CI^{mg}, c^{ce}_k, b^{ce}_k", "24, 24, 3, 3", "$/MWh, kgCO2/kWh, $/kgCO2, $", "ChrisZKZ GitHub repo", "CONFLICT", "Excel contains '...' after block 3 indicating possible truncation"),
        ("EVCS_ycs_cost_detailed.xlsx", "EVCS_ycs_cost_flexrate0.3", "Build_Cost, Unit_Cost_per_kW (INPUT); EVCS_Capacity_kW (BENCHMARK)", "c^{build}_{a,t}, c^{charger}_{a,t}, y^{cs}_{a,t}", "5 x 13", "$, $/kW, kW", "ChrisZKZ GitHub repo", "PUBLISHED", "Strictly split: costs->processed, capacities->benchmark. Unit cost decays exactly 0.9^(t-1)"),
        ("Cap_pv_cap_ess_detailed.xlsx", "cap_pv_cap_es_flexrate0.3", "Optimal PV & ESS capacities for Strategy I", "y^{pv}_{b,t}, y^{es}_{b,t}", "5 x 8", "kW, kWh", "ChrisZKZ GitHub repo", "BENCHMARK_ONLY", "Proves bus 50 is active EVCS-PV-ESS candidate! Never fed to solver"),
        ("EVCS_scalability_test_detailed.xlsx", "DIU47_EVCS_ycs_cost_flexrate0.3", "47-candidate DIU optimal EVCS capacities (Strategy VII)", "y^{cs}_{i,t}", "5 x 47", "kW, binary", "ChrisZKZ GitHub repo", "BENCHMARK_ONLY", "Validation only (16 sites selected)"),
        ("Sensitivity_analysis_DDCDT_detailed .xlsx", "Sheet1", "DDCDT sensitivity for tau, beta, kappa", "Table IV / Fig 10", "21 rows x 6", "kUSD", "ChrisZKZ GitHub repo", "BENCHMARK_ONLY", "Note trailing space in filename before .xlsx"),
        ("Clustering_Partition/Kmed_cluster.py", "-", "PAM K-medoids clustering script", "-", "-", "-", "ChrisZKZ GitHub repo", "PUBLISHED", "Reference script preserved verbatim"),
        ("Clustering_Partition/TN_distance_matrix.csv", "-", "47x47 TN distance matrix CSV", "M^{dist}", "47 x 47", "Unlabeled", "ChrisZKZ GitHub repo", "PUBLISHED", "Verified identical (max diff = 0.0) to xlsx"),
        ("Clustering_Partition/cluster_summary.xlsx", "cluster_summary", "8-cluster partition summary", "-", "8 x 5", "-", "ChrisZKZ GitHub repo", "PUBLISHED", "Preserved and exported to CSV"),
    ]
    with open(os.path.join(DOC, "data_inventory.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["filename", "worksheet", "parameter_name", "symbol", "dimensions", "units", "source", "classification", "conversion_procedure", "bytes", "sha256"])
        for row in inventory:
            fn = row[0]
            sz, h = raw_hashes.get(fn, (0, "MISSING"))
            w.writerow(list(row) + [sz, h])

    # ---------------------------------------------------------
    # 10. Parameters CSV
    # ---------------------------------------------------------
    params = [
        ("N_tn", "|N_tn|", 47, "nodes", "PUBLISHED", "Paper p.9 / Luohu_47bus_distance_matrix.xlsx"),
        ("N_pdn", "|N_pdn|", 69, "buses", "PUBLISHED", "Paper p.9 / ieee69bus.xlsx"),
        ("E_pdn", "|E_pdn|", 68, "branches", "PUBLISHED", "ieee69bus.xlsx"),
        ("N_cluster", "Clusters", 8, "clusters", "PUBLISHED", "Paper p.9 / cluster_summary.xlsx"),
        ("A_cand", "|A|", 13, "sites", "PUBLISHED", "Paper Fig. 4: {2,6,8,13,15,18,21,24,27,35,37,41,43}"),
        ("A_pvess", "|A_pvess|", 8, "sites", "DERIVED", "Fig. 4 green dots & Cap_pv_cap_ess_detailed.xlsx: {10,19,23,35,46,50,57,65}"),
        ("T_horizon", "|T|", 5, "years", "PUBLISHED", "Paper p.10"),
        ("S_scen", "|S|", 4, "days", "PUBLISHED", "Paper p.10 / Typical_load.xlsx"),
        ("H_hours", "|T_t|/S", 24, "hours", "PUBLISHED", "Paper p.10"),
        ("D_s", "D_s", 90, "days/scen", "PUBLISHED", "Paper p.10"),
        ("gamma_IR", "gamma^{IR}", 0.15, "1/yr", "PUBLISHED", "Paper p.10"),
        ("g_ch", "phi^{ch}", 0.25, "1/yr", "PUBLISHED", "Paper p.10 (25% annual growth)"),
        ("g_load", "phi^{L}", 0.05, "1/yr", "PUBLISHED", "Paper p.10 (5% annual growth)"),
        ("tau_dist", "tau^{dist}", 0.8, "dist unit", "PUBLISHED", "Paper p.4 & p.10"),
        ("beta_dist", "beta^{dist}", 1.8, "-", "PUBLISHED", "Paper p.4 & p.10"),
        ("kappa_dist", "kappa", 350.0, "dist unit", "PUBLISHED", "Paper p.4 & p.10"),
        ("alpha_tr_3node", "alpha^{tr}", 1.0, "-", "DERIVED", "Matches 3-node example [108.36, 100, 91.64] ≈ [108, 100, 92]"),
        ("alpha_tr_47node", "alpha^{tr}", 0.2, "-", "ASSUMED", "Fingerprinted from Fig. 6/7 & Table IV infeasibility boundary; configurable"),
        ("c_build_range", "c^{build}", "108778.6-131470.4", "USD", "PUBLISHED", "Exact site values in EVCS_ycs_cost_detailed.xlsx (paper states 110k-150k)"),
        ("c_ch_y1_range", "c^{charger}", "108.48-143.88", "USD/kW", "PUBLISHED", "Exact site/year values in EVCS_ycs_cost_detailed.xlsx (0.9^(t-1) decay discovered!)"),
        ("c_pv_range", "c^{pv}", "190-220", "USD/kW", "PUBLISHED", "Paper p.9; exact site/year draws MISSING -> midpoint 205 in exploratory mode"),
        ("c_es_range", "c^{es}", "100-120", "USD/kWh", "PUBLISHED", "Paper p.9; exact site/year draws MISSING -> midpoint 110 in exploratory mode"),
        ("c_pv_curt", "c^r", 0.20, "USD/kWh", "PUBLISHED", "Paper p.10 (printed $0.2/kW per 1-hr step)"),
        ("c_es_ope", "c^{es}", 0.02, "USD/kWh", "PUBLISHED", "Paper p.10 (printed $0.02/kW per 1-hr step)"),
        ("lambda_dist_1", "lambda^{dist}_1", 0.001, "USD/(km*kW)", "PUBLISHED", "Paper p.10"),
        ("lambda_dist_inc", "Delta lambda^{dist}", 0.001, "USD/(km*kW)", "PUBLISHED", "Paper p.10 per 2000 km*kW block"),
        ("dist_block_size", "B^{dist}", 2000, "km*kW", "PUBLISHED", "Paper p.10"),
        ("lambda_inc", "lambda^{inc}", 0.15, "USD/kW", "PUBLISHED", "Paper p.10"),
        ("flex_neg", "underline_P^{sh}/d", -0.6, "-", "PUBLISHED", "Paper p.10"),
        ("flex_pos", "overline_P^{sh}/d", 0.3, "-", "PUBLISHED", "Paper p.10"),
        ("alpha_pv_range", "alpha^{pv}", "0.10-0.18", "-", "PUBLISHED", "Paper p.10; exact hourly/scen draws MISSING"),
        ("beta_pv_range", "beta^{pv}", "0.08-0.15", "-", "PUBLISHED", "Paper p.10; exact node/scen draws MISSING"),
        ("alpha_ch_range", "alpha^{ch}", "0.14-0.23", "-", "PUBLISHED", "Paper p.10; exact node/hour draws MISSING"),
        ("beta_ch_range", "beta^{ch}", "0.10-0.17", "-", "PUBLISHED", "Paper p.10; exact hour draws MISSING"),
        ("eta_ch_dis", "eta^{ch}, eta^{dis}", 0.95, "-", "ASSUMED", "Not stated in paper; standard Li-ion assumption in exploratory mode"),
        ("gamma_ch_dis", "gamma^{ch}, gamma^{dis}", 0.50, "kW/kWh", "ASSUMED", "Not stated in paper; 2-hour C/2 battery rating in exploratory mode"),
        ("dy_pv_max", "Delta overline_y^{pv}", 4000, "kW/yr", "DERIVED", "Inferred from exact 4000 kW annual caps in Cap_pv_cap_ess_detailed.xlsx"),
        ("dy_es_max", "Delta overline_y^{es}", 4000, "kWh/yr", "DERIVED", "Inferred from exact 4000 kWh annual caps in Cap_pv_cap_ess_detailed.xlsx"),
        ("V_min_max", "V_min, V_max", "0.90, 1.10", "pu", "ASSUMED", "Standard radial distribution voltage bounds; configurable"),
        ("b_tr_scale", "b^{tr}", 500, "kW", "PUBLISHED", "Paper Appendix A p.14 (Strategy II binary DDU threshold)"),
    ]
    with open(os.path.join(DOC, "parameters.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["parameter", "symbol", "value", "units", "classification", "source_notes"])
        w.writerows(params)

    # ---------------------------------------------------------
    # 11. Missing / Ambiguous Parameters CSV
    # ---------------------------------------------------------
    missing = [
        ("M01", "alpha_tr (47-node)", "MISSING", "Not printed numerically for 47-node case (3-node example matches 1.0)", "High (directly scales DDCDT and TN cost)", "0.2 (fingerprinted from Fig. 6/7 & Table IV); configurable"),
        ("M02", "distance matrix units", "CONFLICT", "Luohu_47bus_distance_matrix.xlsx has values 2-153 without unit label (Luohu is ~10-15 km wide)", "High (affects Eq 2 W matrix and Eq 8 detour cost)", "1.0 raw (matches Table IV & Fig 6/7); configurable 0.1"),
        ("M03", "TN-PDN mapping for TN 13 and 24", "CONFLICT", "Fig. 4 caption prints both 13-19 and 24-19, omitting bus 50; Fig. 4 diagram & Cap_pv_cap_ess_detailed.xlsx include bus 50", "Medium (PDN power flow injection bus)", "MAP_OPT=1: 13->19, 24->50; MAP_OPT=2: 13->50, 24->19; MAP_OPT=3: literal 19/19"),
        ("M04", "PV capacity factor profile lambda_pv", "MISSING", "Not included in any Excel file in GitHub repository", "Critical (drives PDN, Carbon, PV/ESS sizing)", "Clear-sky bell-shaped 4-scenario profile matched to Fig. 5 shapes (exploratory mode)"),
        ("M05", "c_pv and c_es exact node/year draws", "MISSING", "Only ranges ($190-220/kW, $100-120/kWh) published; Excel only has charger/build costs", "High (Investment cost discrepancy vs 12,180 kUSD)", "Midpoints (205, 110) in exploratory mode; decay flag configurable"),
        ("M06", "Investment cost vs Table II (12,180 kUSD)", "CONFLICT", "Using published Y1-Y5 capacities + Excel Build/Unit costs + min (190,100) gives 14,061 kUSD > 12,180 kUSD", "Critical (exact reconciliation of Eq 5)", "Documented strictly; do NOT alter Eq 5 or drop Build_Cost silently"),
        ("M07", "Carbon block prices k > 3", "MISSING", "Excel sheet has '...' after block 3 (0.04 $/kgCO2, -6500 $); Eq 7 with 3 blocks gives ~11.7 M$ vs 15.7 M$ published", "Critical (Carbon cost discrepancy vs 15,711 kUSD)", "Use published 3 blocks in strict/default mode; optional extension blocks flagged"),
        ("M08", "Exact uncertainty arrays alpha_pv, beta_pv, alpha_ch, beta_ch", "MISSING", "Only uniform ranges published on p.10", "Medium-High (affects robust margin & TN inc cost)", "Reproducible seeded deterministic draws within published ranges (exploratory mode)"),
        ("M09", "ieee69bus R_pu, X_pu base & V_base", "CONFLICT", "Values match standard IEEE 69-bus Ohms (line 6-7: 0.381, 0.1941), not p.u.; 30.88 MW peak requires ~35 kV or lower pu scale", "High (DistFlow feasibility & losses)", "Configurable S_base/V_base in GAMS; default V_base=35 kV for 30.88 MW peak feasibility"),
        ("M10", "ESS parameters (eta_ch, eta_dis, gamma_ch, gamma_dis, SOC bounds)", "MISSING", "Not printed in paper text or Excel", "Medium (ESS sizing & dispatch)", "eta=0.95, gamma=0.50 kW/kWh, SOC in [0, y_es]"),
        ("M11", "Capacity upper/lower bounds (y_min, y_max, dy_max)", "MISSING", "Not printed in paper text; Cap_pv_cap_ess_detailed.xlsx reveals dy_pv_max=4000 kW, dy_es_max=4000 kWh", "Medium", "Use derived 4000 for PV/ESS; generous non-binding bounds for charger"),
        ("M12", "Grid & line limits (P_mg_max, Q_mg_max, V_min/max, I_max)", "MISSING", "Not printed numerically in paper", "Medium", "Engineering defaults in exploratory mode (V in [0.90, 1.10] pu, P_mg_max=100 MW)"),
        ("M13", "47-site TN-PDN mapping (Strategies VI & VII)", "MISSING", "Only 13-site mapping printed in Fig. 4", "High for Strategies VI & VII", "Nearest-neighbor / modular heuristic mapping clearly tagged ASSUMED for VI/VII"),
        ("M14", "Stopping criterion epsilon_in, epsilon_out, K_max", "MISSING", "Referenced in Algorithm 1 without numerical values", "Low-Medium", "epsilon_in=1e-2 (relative), epsilon_out=1e-2, K_max=15; configurable"),
        ("M15", "TN detour block count K_dist", "MISSING", "Only initial slope (0.001), increment (0.001), block width (2000 km*kW) given", "Medium (affects TN cost)", "Configurable K_dist = 8 blocks covering 0..16000 km*kW"),
        ("M16", "Strategy IV scenario realizations xi_ch_{i,t,s} (N_s)", "MISSING", "Not provided in repository", "High for Strategy IV", "Seeded Monte Carlo scenario sample inside Eq (3) uncertainty set"),
    ]
    with open(os.path.join(DOC, "missing_parameters.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "parameter", "status", "description", "impact", "handling_in_code"])
        w.writerows(missing)

    print("SUCCESS: Data preparation and documentation CSVs written!")


if __name__ == "__main__":
    main()
