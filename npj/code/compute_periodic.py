"""Long-run performance of periodic bang-bang schedules; writes results_periodic.json.

A periodic schedule has period tau and spends a fraction d of each period at mu_max and the rest
at mu_min. Its long-run average population is computed on the exact periodic orbit (fixed point
of the one-period map, found with a Newton-type root finder).

Run:  python3 compute_periodic.py      (about 15 min on 4 cores)
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, root

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hydra as H

P = H.PARAMS


def period_map(x, p, tau, d):
    y = np.concatenate([x, [0.0]])
    for mu, dur in [(H.MU_MAX, d * tau), (H.MU_MIN, (1 - d) * tau)]:
        if dur > 1e-12:
            y = solve_ivp(H._aug, (0, dur), y, args=(mu, p), rtol=1e-11, atol=1e-13).y[:, -1]
    return y[:4], y[4]


def periodic_average(p, tau, d):
    """Average of N over one period of the periodic orbit."""
    if d <= 0:
        return float(H.equilibrium(H.MU_MIN, p)[1:].sum())
    if d >= 1:
        return float(H.equilibrium(H.MU_MAX, p)[1:].sum())
    x = H.equilibrium(H.MU_MAX * d + H.MU_MIN * (1 - d), p)
    for _ in range(max(5, int(20 / tau))):
        x, _ = period_map(x, p, tau, d)
    sol = root(lambda z: period_map(z, p, tau, d)[0] - z, x, method='hybr', tol=1e-12,
               options=dict(maxfev=40))
    x = sol.x if sol.success else x
    return float(period_map(x, p, tau, d)[1] / tau)


TAUS = [0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10]
DS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]


def best_periodic(kS):
    p = dict(P, kS=float(kS))
    nmin = float(H.equilibrium(H.MU_MIN, p)[1:].sum())
    nmax = float(H.equilibrium(H.MU_MAX, p)[1:].sum())
    vals = {(t, d): periodic_average(p, t, d) for t in TAUS for d in DS}
    (t0, d0), v0 = max(vals.items(), key=lambda kv: kv[1])
    # search restricted to tau in [0.5, 12], d in [0.02, 0.98] (shorter periods are slow to evaluate
    # and approach an intermediate constant mortality, which is never better than the best constant)
    f = lambda z: -periodic_average(p, min(max(z[0], 0.5), 12.0), min(max(z[1], 0.02), 0.98))
    r = minimize(f, [t0, d0], method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-9, maxiter=60))
    tb, db, vb = ((min(max(float(r.x[0]), 0.5), 12.0), min(max(float(r.x[1]), 0.02), 0.98), -float(r.fun))
                  if -r.fun > v0 else (t0, d0, v0))
    print(f'  kS={kS:.4f} gain={100 * (vb / max(nmin, nmax) - 1):+.3f}% tau={tb:.2f} d={db:.2f}', flush=True)
    return dict(kS=float(kS), N_min=nmin, N_max=nmax, best_static=max(nmin, nmax),
                tau=tb, d=db, best_periodic=vb, gain=100 * (vb / max(nmin, nmax) - 1))


def long_horizon(kS, T=30.0):
    """Optimal schedule over a long horizon at a given kappa_S (direct method + refinement)."""
    p = dict(P, kS=kS)
    x0 = H.equilibrium(2.5, p)
    u, jdir = H.direct_optimum(x0, T, 1.0, 1.0, p, n=int(15 * T))
    arcs = H.arcs_from_grid(u, T)
    first, sw, jopt = H.refine(x0, T, arcs, 1.0, 1.0, p)
    jmax = H.objective_bang(x0, T, 'max', [], 1.0, 1.0, p)
    jmin = H.objective_bang(x0, T, 'min', [], 1.0, 1.0, p)
    print('  long horizon done', flush=True)
    return {str(T): dict(kS=kS, arcs_direct=arcs, first=first, switches=sw, J_opt=jopt,
                         J_direct=jdir, J_max=jmax, J_min=jmin, x0=x0.tolist())}


def heat_cell(args):
    kS, t, d = args
    return periodic_average(dict(P, kS=kS), t, d)


def main():
    out = {}
    crit = H.criterion(P)
    ks = sorted(set(np.round(np.linspace(1.0, 3.0, 21), 4).tolist()
                    + np.round(np.linspace(crit - 0.15, crit + 0.15, 7), 4).tolist()))
    with Pool(os.cpu_count() or 1) as pool:
        long_job = pool.apply_async(long_horizon, (crit,))
        out['sweep'] = pool.map(best_periodic, ks, chunksize=1)
        print('sweep done', flush=True)
        taus = np.linspace(0.5, 10, 20)
        ds = np.linspace(0.05, 0.95, 19)
        cells = [(crit, t, d) for d in ds for t in taus]
        v = np.array(pool.map(heat_cell, cells)).reshape(len(ds), len(taus))
        out['long'] = long_job.get()
    nstat = float(H.equilibrium(H.MU_MAX, dict(P, kS=crit))[1:].sum())
    out['heat'] = dict(kS=crit, taus=taus.tolist(), ds=ds.tolist(), avg=v.tolist(), best_static=nstat)

    print('long done', flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_periodic.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
