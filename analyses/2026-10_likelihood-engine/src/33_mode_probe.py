#!/usr/bin/env python3
"""33_mode_probe.py -- check (not an analysis): hierarchical scales at the L-BFGS joint mode, stages B/D (notes G.4.54)."""
import importlib.util, sys, pathlib, numpy as np
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sampler", HERE / "28_sampler.py"); S = importlib.util.module_from_spec(spec)
sys.modules["sampler"] = S; spec.loader.exec_module(S)
jnp = S.jnp
for hbar, stage in ((0.10, "B"), (0.10, "D"), (0.0, "D")):
    B = S.p24.build(210, 5.5, hbar, False)
    m = S.Toy(B, stage)
    pos, lp, nit, ok = m.find_mode(m.truth_position())
    d = {k: np.asarray(v) for k, v in m.derived(pos).items()}
    t = m.truth_position()
    out = dict(sigma_r=float(d["sigma_r"]))
    out["eta_sq_mode"] = float(jnp.sum(pos["eta"] ** 2))
    if stage == "D":
        out.update(sigma_a=float(d["sigma_a"]), sigma_b=float(d["sigma_b"]),
                   eta_a_sq_mode=float(jnp.sum(pos["eta_a"] ** 2)), zeta_sq_mode=float(jnp.sum(pos["zeta"] ** 2)))
    print(hbar, stage, "lp_mode", round(lp, 1), "iters", nit, ok, {k: round(v, 3) for k, v in out.items()}, flush=True)
