"""Check (not a result): in one uniform null draw, what share of moved second molecules lands in analysed (eligible) cells,
and what share of the moved pool is copy molecules (on the smaller branch of a pair called at c_apply)?"""
import importlib.util, sys, json, numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location("k5d", "/data1/choij10/justin/pando/analyses/2026-11_q0-rate/src/38_k5d_nullcut.py")
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
A, D, EK = K.A, K.D, K.EK
g = sys.argv[1]
E = D.build_entries(g)
ent, kept = E["ent"], E["kept"]
e0 = ent.copy(); e0["n_C"] = e0.groupby(["clone", "TargetBC"])["CellID"].transform("size"); e0.loc[e0["clone"] == "__none__", "n_C"] = 0
car = e0[(e0["n_C"] >= K.MINC) & e0["fork"].notna()]
mode = car.groupby(["clone", "TargetBC", "fork"]).size().rename("k").reset_index().sort_values("k", ascending=False).drop_duplicates(["clone", "TargetBC"])
mode = mode[mode["k"] >= 3].rename(columns={"fork": "F0"})
e0 = e0.merge(mode[["clone", "TargetBC", "F0"]], on=["clone", "TargetBC"], how="left"); e0["foreign"] = e0["Y"] & (e0["fork"] != e0["F0"])
pc = e0.groupby("CellID").agg(n=("Y", "size"), yf=("foreign", "sum")); dbl = set(pc.index[(pc["yf"] / pc["n"]) >= K.CUT])
ent = ent[~ent["CellID"].isin(dbl)].reset_index(drop=True)
ent["n_C"] = ent.groupby(["clone", "TargetBC"])["CellID"].transform("size"); ent.loc[ent["clone"] == "__none__", "n_C"] = 0
elig = ent[ent["n_C"] >= K.MINC]
km = kept[~kept["CellID"].isin(dbl)][EK + ["mid", "rank"]].merge(elig[EK + ["cap"]], on=EK)
allsec = kept[~kept["CellID"].isin(dbl) & (kept["rank"] >= 1)][EK].merge(ent[EK + ["n_C"]], on=EK)
print(g, "eligible share of entries (cell x tape):", round(len(elig) / len(ent), 3))
print(g, "second molecules in eligible cells / all second molecules:", round((allsec["n_C"] >= K.MINC).mean(), 3), len(allsec))
mv = km[km["rank"] >= 1]
rng = np.random.default_rng(1)
new = A.uniform_recipients(mv, ent[["CellID", "cap", "TargetBC", "U"]], rng)
eset = set(map(tuple, elig[EK].to_numpy()))
ret = np.mean([(c, z) in eset for c, z in zip(new, mv["TargetBC"])])
print(g, "moved second molecules:", len(mv), " retained in eligible cells:", round(ret, 3))
