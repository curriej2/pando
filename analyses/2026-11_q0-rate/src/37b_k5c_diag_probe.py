import importlib.util, sys, numpy as np, pandas as pd
sys.argv = ["x", "Mouse3"]
spec = importlib.util.spec_from_file_location("k5c", "/data1/choij10/justin/pando/analyses/2026-11_q0-rate/src/37_k5c_calls.py")
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
# replicate main up to the shuffle, then dump shuffled calls
orig_run = K.run
store = {}
def run_wrap(km, kall, ent, info, **kw):
    R, N = orig_run(km, kall, ent, info, **kw)
    store.setdefault("runs", []).append((R, N, km, kall, ent))
    return R, N
K.run = run_wrap
K.main("Mouse3")
Rs, Ns, shm, sh, ent = store["runs"][-1]
c = Rs[Rs["called"]].copy()
nC = ent.groupby(["clone", "TargetBC"]).size()
c["nC"] = [nC.get((a, b), 0) for a, b in zip(c["clone"], c["TargetBC"])]
print("shuffled called:", len(c), " N:", Ns)
print(c[["k", "nL", "nS", "T", "p", "eps_median", "psi_large", "nC"]].describe().round(4).to_string())
print(c["k"].value_counts().to_string())
# expected T under null vs observed, rough
print((c["T"] / (c["nL"] * c["eps_median"])).describe().round(2).to_string())
# how many shuffled-called S molecules came from the SAME clone (prefix shared)? level>=2 implies same-clone origin
print("level>=2 share:", float((c["k"] >= 2).mean()))
Ro = store["runs"][0][0]
print("observed called:", int(Ro["called"].sum()))
