"""Compute every number and curve reported in the manuscript; writes results.json.

Run:  python3 compute.py      (about 10-20 min; the kappa_S sweep runs in parallel)
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize_scalar

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hydra as H

P = H.PARAMS
T_MAIN = 10.0
X_FAR = np.array([1.0, 5.0, 4.0, 3.0])


def const_values(x0, T, a=1.0, b=1.0, p=P):
    jmax = H.objective_bang(x0, T, 'max', [], a, b, p)
    jmin = H.objective_bang(x0, T, 'min', [], a, b, p)
    return jmax, jmin


def single_switch(x0, T, a=1.0, b=1.0, p=P):
    """Best control of the form mu_max on [0, s], mu_min on [s, T] (s = 0: mu_min throughout)."""
    f = lambda s: -H.objective_bang(x0, T, 'max', [s], a, b, p)
    grid = np.linspace(0, T, 81)
    vals = [f(s) for s in grid]
    k = int(np.argmin(vals))
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options=dict(xatol=1e-8))
    s, v = (float(r.x), -float(r.fun)) if -r.fun >= -vals[k] else (float(grid[k]), -vals[k])
    return s, v


def full_case(x0, T, a=1.0, b=1.0, p=P, n=200):
    u, jdir = H.direct_optimum(x0, T, a, b, p, n=n)
    arcs = H.arcs_from_grid(u, T)
    first, sw, jopt = H.refine(x0, T, arcs, a, b, p)
    jmax, jmin = const_values(x0, T, a, b, p)
    return dict(arcs_direct=arcs, J_direct=jdir, first=first, switches=sw, J_opt=jopt,
                J_max=jmax, J_min=jmin, u_grid=u.tolist())


def kappa_case(kS):
    p = dict(P, kS=float(kS))
    x0 = H.equilibrium(2.5, p)
    u, jdir = H.direct_optimum(x0, T_MAIN, 1.0, 1.0, p, n=150)
    arcs = H.arcs_from_grid(u, T_MAIN)
    first, sw, jopt = H.refine(x0, T_MAIN, arcs, 1.0, 1.0, p)
    jmax, jmin = const_values(x0, T_MAIN, 1.0, 1.0, p)
    ts = [0.0] + sw + [T_MAIN]
    labels = [(first if k % 2 == 0 else ('min' if first == 'max' else 'max')) for k in range(len(ts) - 1)]
    t_max = sum(ts[k + 1] - ts[k] for k in range(len(ts) - 1) if labels[k] == 'max')
    n_int = sum(1 for arc in arcs if arc[0] == 'int')
    return dict(kS=float(kS), criterion=H.criterion(p), arcs_direct=arcs, first=first, switches=sw,
                J_opt=jopt, J_max=jmax, J_min=jmin, frac_max=t_max / T_MAIN, intermediate_arcs=n_int,
                Nstar_min=float(H.equilibrium(H.MU_MIN, p)[1:].sum()),
                Nstar_max=float(H.equilibrium(H.MU_MAX, p)[1:].sum()))


def main():
    out = {}
    crit = H.criterion(P)
    e_min, e_max = H.equilibrium(H.MU_MIN, P), H.equilibrium(H.MU_MAX, P)
    s = P['sig'] + P['muA']
    theta_cap = (P['sig'] * P['gam'] * P['kS'] * (4 * P['beta'] * P['kA'] + P['gam'] * P['kJ'])
                 - P['kA'] * (2 * P['beta'] + P['gam']) * (4 * P['beta'] * P['kA'] * P['muJ'] + P['gam'] * P['kJ'] * s))
    out['table'] = dict(R_star=float(e_min[0]), eq_min=e_min.tolist(), eq_max=e_max.tolist(),
                        N_min=float(e_min[1:].sum()), N_max=float(e_max[1:].sum()), criterion=float(crit),
                        Theta=float(theta_cap),
                        max_real_eig=float(max(np.linalg.eigvals(H.jac(H.equilibrium(m, P), m, P)).real.max()
                                               for m in np.linspace(0.05, 20, 400))))
    print('table done', flush=True)

    cases = {'eq25': H.equilibrium(2.5, P), 'eqmin': e_min, 'eqmax': e_max, 'far': X_FAR,
             'small': np.array([1.0, 0.2, 0.2, 0.2])}
    out['cases'] = {}
    for name, x0 in cases.items():
        out['cases'][name] = dict(x0=np.asarray(x0).tolist(), **full_case(x0, T_MAIN))
        print('case', name, out['cases'][name]['first'], out['cases'][name]['switches'], flush=True)

    x0 = cases['eq25']
    out['horizon'] = []
    for T in [1, 1.5, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40]:
        s_opt, jopt = single_switch(x0, T)
        jmax, jmin = const_values(x0, T)
        out['horizon'].append(dict(T=T, switch=s_opt, J_opt=jopt, J_max=jmax, J_min=jmin))
    # structure check with the direct method at a few horizons
    out['horizon_check'] = {}
    for T in [2.0, 5.0, 20.0]:
        u, jdir = H.direct_optimum(x0, T, n=int(20 * T))
        out['horizon_check'][str(T)] = dict(arcs=H.arcs_from_grid(u, T), J_direct=jdir)
    print('horizon done', flush=True)

    out['weights'] = []
    for w in np.linspace(0, 1, 21):
        a, b = 1 - w, w
        s_opt, jopt = single_switch(x0, T_MAIN, a, b)
        jmax, _ = const_values(x0, T_MAIN, a, b)
        out['weights'].append(dict(w=float(w), switch=s_opt, terminal_arc=T_MAIN - s_opt, J_opt=jopt, J_max=jmax))
    out['weights_check'] = {}
    for w in [0.0, 1.0]:
        u, jdir = H.direct_optimum(x0, T_MAIN, 1 - w, w)
        out['weights_check'][str(w)] = dict(arcs=H.arcs_from_grid(u, T_MAIN), J_direct=jdir)
    print('weights done', flush=True)

    ks = sorted(set(np.round(np.linspace(1.0, 3.0, 21), 4).tolist() + [round(crit, 4) - 0.02, round(crit, 4) + 0.02]))
    with Pool(min(len(ks), os.cpu_count() or 1)) as pool:
        out['kappa'] = pool.map(kappa_case, ks)
    print('kappa done', flush=True)

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
