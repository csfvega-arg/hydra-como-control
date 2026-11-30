"""Stage-structured consumer-resource model with controlled senior mortality.

State x = (R, J, A, S), control u = mu_S(t) in [mu_min, mu_max].
Objective (maximised): a * int_0^T N dt + b * N(T),  N = J + A + S.
Costate convention: H = a N + <p, F(x, u)> is maximised; switching function phi = -p_S S.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, minimize_scalar

PARAMS = dict(pi=10.0, kJ=1.0, kA=2.5, kS=2.0, beta=1.0, gam=1.0, muJ=1.0, muA=0.5, sig=1.0)
MU_MIN, MU_MAX = 1.0, 3.6


# ---------------------------------------------------------------- model
def rhs(x, mu, p):
    R, J, A, S = x
    return np.array([
        p['pi'] - (p['kJ'] * J + p['kA'] * A + p['kS'] * S) * R,
        (p['beta'] * p['kA'] * A - p['gam'] * p['kJ'] * J) * R - p['muJ'] * J,
        p['gam'] * p['kJ'] * J * R - (p['sig'] + p['muA']) * A,
        p['sig'] * A - mu * S,
    ])


def jac(x, mu, p):
    R, J, A, S = x
    b, kJ, kA, kS, g = p['beta'], p['kJ'], p['kA'], p['kS'], p['gam']
    return np.array([
        [-(kJ * J + kA * A + kS * S), -kJ * R, -kA * R, -kS * R],
        [b * kA * A - g * kJ * J, -g * kJ * R - p['muJ'], b * kA * R, 0.0],
        [g * kJ * J, g * kJ * R, -(p['sig'] + p['muA']), 0.0],
        [0.0, 0.0, p['sig'], -mu],
    ])


def r_star(p):
    s = p['sig'] + p['muA']
    return (s + np.sqrt(s ** 2 + 4 * p['beta'] * p['kA'] * s * p['muJ'] / (p['gam'] * p['kJ']))) / (2 * p['beta'] * p['kA'])


def equilibrium(mu, p):
    R = r_star(p)
    A = p['pi'] * p['gam'] * mu / (mu * (p['sig'] + p['muA']) + p['gam'] * R * (p['kA'] * mu + p['kS'] * p['sig']))
    J = (p['sig'] + p['muA']) * A / (p['gam'] * p['kJ'] * R)
    S = p['sig'] * A / mu
    return np.array([R, J, A, S])


def criterion(p):
    """Right-hand side of the Hydra criterion: kS > (kJ J* + kA A*)/(J* + A*)  (independent of mu_S)."""
    R = r_star(p)
    theta = (p['sig'] + p['muA']) / (p['gam'] * p['kJ'] * R)  # J*/A*
    return (p['kJ'] * theta + p['kA']) / (theta + 1)


# ---------------------------------------------------- direct optimisation
def _rk4_path(u, x0, T, p, sub):
    n = len(u)
    h = T / (n * sub)
    X = np.empty((n * sub + 1, 4))
    X[0] = x0
    x = np.array(x0, float)
    k = 0
    for i in range(n):
        m = u[i]
        for _ in range(sub):
            k1 = rhs(x, m, p); k2 = rhs(x + h / 2 * k1, m, p)
            k3 = rhs(x + h / 2 * k2, m, p); k4 = rhs(x + h * k3, m, p)
            x = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            k += 1
            X[k] = x
    return X, h


def _value_and_gradient(u, x0, T, a, b, p, sub):
    """Objective and its gradient w.r.t. a piecewise-constant control (adjoint method).

    The gradient on interval k is the integral of phi = -p_S S over that interval.
    """
    n = len(u)
    X, h = _rk4_path(u, x0, T, p, sub)
    N = X[:, 1:].sum(axis=1)
    val = a * h * (N.sum() - 0.5 * (N[0] + N[-1])) + b * N[-1]
    q = np.array([0.0, b, b, b])
    ones = np.array([0.0, 1.0, 1.0, 1.0])

    def qdot(q, x, m):
        return -(a * ones + jac(x, m, p).T @ q)

    G = np.zeros(n)
    idx = len(X) - 1
    for i in reversed(range(n)):
        m = u[i]
        for _ in range(sub):
            x1, x0_ = X[idx], X[idx - 1]
            xm = 0.5 * (x1 + x0_)
            phi1 = -q[3] * x1[3]
            k1 = qdot(q, x1, m); k2 = qdot(q - h / 2 * k1, xm, m)
            k3 = qdot(q - h / 2 * k2, xm, m); k4 = qdot(q - h * k3, x0_, m)
            q = q - h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            G[i] += 0.5 * h * (phi1 - q[3] * x0_[3])
            idx -= 1
    return val, G


def direct_optimum(x0, T, a=1.0, b=1.0, p=PARAMS, n=200, sub=8, mu_min=MU_MIN, mu_max=MU_MAX):
    """Optimal piecewise-constant control without assuming its structure (projected quasi-Newton)."""
    u0 = np.full(n, 0.5 * (mu_min + mu_max))
    fun = lambda u: tuple(-v for v in _value_and_gradient(u, x0, T, a, b, p, sub))
    res = minimize(fun, u0, jac=True, method='L-BFGS-B', bounds=[(mu_min, mu_max)] * n,
                   options=dict(maxiter=1000, ftol=1e-14, gtol=1e-10))
    return res.x, -res.fun


def arcs_from_grid(u, T, mu_min=MU_MIN, mu_max=MU_MAX, tol=1e-3):
    """Summarise a grid control as a list of (label, t_start, t_end)."""
    n = len(u)
    t = np.linspace(0, T, n + 1)
    lab = np.where(u > mu_max - tol, 'max', np.where(u < mu_min + tol, 'min', 'int'))
    arcs, s = [], 0
    for k in range(1, n + 1):
        if k == n or lab[k] != lab[s]:
            arcs.append((str(lab[s]), float(t[s]), float(t[k])))
            s = k
    return arcs


# --------------------------------------------- bang-bang refinement (exact)
def _aug(t, y, mu, p):
    return np.concatenate([rhs(y[:4], mu, p), [y[1] + y[2] + y[3]]])


def simulate_bang(x0, T, first, switches, p=PARAMS, mu_min=MU_MIN, mu_max=MU_MAX, dense=False):
    """Simulate a bang-bang control starting at `first` ('max'/'min') with given switching times."""
    ts = [0.0] + [min(max(s, 0.0), T) for s in switches] + [T]
    mus = [mu_max, mu_min] if first == 'max' else [mu_min, mu_max]
    y = np.concatenate([np.asarray(x0, float), [0.0]])
    segs = []
    for k in range(len(ts) - 1):
        mu = mus[k % 2]
        if ts[k + 1] > ts[k]:
            sol = solve_ivp(_aug, (ts[k], ts[k + 1]), y, args=(mu, p), rtol=1e-10, atol=1e-12,
                            dense_output=dense)
            y = sol.y[:, -1]
            segs.append((ts[k], ts[k + 1], mu, sol))
    return y, segs


def objective_bang(x0, T, first, switches, a=1.0, b=1.0, p=PARAMS, **kw):
    y, _ = simulate_bang(x0, T, first, switches, p=p, **kw)
    return a * y[4] + b * y[1:4].sum()


def refine(x0, T, arcs, a=1.0, b=1.0, p=PARAMS, **kw):
    """Polish switching times of the structure found by the direct method."""
    first = arcs[0][0]
    guess = [arc[1] for arc in arcs[1:]]
    if not guess:
        return first, [], objective_bang(x0, T, first, [], a, b, p, **kw)
    if len(guess) == 1:
        r = minimize_scalar(lambda s: -objective_bang(x0, T, first, [s], a, b, p, **kw),
                            bounds=(max(0.0, guess[0] - 0.5), min(T, guess[0] + 0.5)), method='bounded',
                            options=dict(xatol=1e-7))
        return first, [float(r.x)], -float(r.fun)
    r = minimize(lambda s: -objective_bang(x0, T, first, sorted(s), a, b, p, **kw), guess,
                 method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-12, maxiter=4000))
    return first, sorted(map(float, r.x)), -float(r.fun)


def costate_phi(x0, T, first, switches, a=1.0, b=1.0, p=PARAMS, npts=800, **kw):
    """Integrate the adjoint system backwards along a bang-bang solution; return t, x(t), phi(t)."""
    _, segs = simulate_bang(x0, T, first, switches, p=p, dense=True, **kw)

    def state(t):
        for (t0, t1, mu, sol) in segs:
            if t0 <= t <= t1:
                return sol.sol(t)[:4], mu
        return segs[-1][3].sol(t)[:4], segs[-1][2]

    ones = np.array([0.0, 1.0, 1.0, 1.0])

    def adj(t, q):
        x, mu = state(t)
        return -(a * ones + jac(x, mu, p).T @ q)

    tt = np.linspace(T, 0, npts)
    sol = solve_ivp(adj, (T, 0), np.array([0.0, b, b, b]), t_eval=tt, rtol=1e-10, atol=1e-12, max_step=T / 400)
    t = sol.t[::-1]
    Q = sol.y[:, ::-1]
    X = np.array([state(s)[0] for s in t]).T
    return t, X, -Q[3] * X[3]
