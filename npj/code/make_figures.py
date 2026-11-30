"""Draw Figures 2-4 of the manuscript from results.json (run compute.py first).

Run:  python3 make_figures.py      -> ../figures/fig2.pdf, fig3.pdf, fig4.pdf (+ PNG previews)
"""
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpecFromSubplotSpec
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hydra as H

FIG = os.path.join(HERE, '..', 'figures')
P = H.PARAMS
RES = json.load(open(os.path.join(HERE, 'results.json')))

# Stage colours follow the schematic (Fig. 1): J green, A blue, S gold. Validated (all pairs, CVD).
C_J, C_A, C_S = '#008a17', '#257de0', '#f2a600'
INK, INK2, GRID, BAND = '#191919', '#666666', '#e6e6e6', '#f2f2f2'
GRAYS = ['#b3b3b3', '#808080', '#4d4d4d', '#191919']   # ordinal ramp for kappa_S

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.5, 'axes.labelsize': 7.5, 'axes.titlesize': 7.5,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
    'text.color': INK, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'axes.spines.top': False, 'axes.spines.right': False, 'lines.linewidth': 1.4,
    'pdf.fonttype': 42, 'savefig.dpi': 300,
})
W2 = 7.08  # double-column width (180 mm)


def panel_label(ax, s, dx=-0.13, dy=1.0):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9, fontweight='bold', va='bottom', ha='left')


def grid(ax, axis='y'):
    ax.grid(axis=axis, color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def save(fig, name):
    fig.savefig(os.path.join(FIG, name + '.pdf'), bbox_inches='tight')
    fig.savefig(os.path.join(FIG, name + '.png'), bbox_inches='tight', dpi=200)
    plt.close(fig)


def stacked(ax, t, X, labels=True, ymax=None):
    """Stacked areas J (bottom), A, S (top) with a thin surface gap between bands."""
    J, A, S = X[1], X[2], X[3]
    base = np.zeros_like(t)
    for y, c, name in [(J, C_J, 'J'), (A, C_A, 'A'), (S, C_S, 'S')]:
        ax.fill_between(t, base, base + y, color=c, alpha=0.85, lw=0)
        ax.plot(t, base + y, color='white', lw=0.9)
        if labels:
            k = int(0.97 * (len(t) - 1))
            ax.text(t[k], base[k] + 0.5 * y[k], {'J': 'Juveniles', 'A': 'Adults', 'S': 'Seniors'}[name],
                    ha='right', va='center', fontsize=6.5, color='white' if name != 'S' else INK,
                    fontweight='bold')
        base = base + y
    ax.plot(t, base, color=INK, lw=0.8)
    ax.set_ylim(0, ymax if ymax else 1.08 * base.max())
    ax.set_xlim(t[0], t[-1])
    grid(ax)


def control_strip(ax, t, mu, lo=H.MU_MIN, hi=H.MU_MAX):
    ax.step(t, mu, where='post', color=INK, lw=1.2)
    ax.set_ylim(lo - 0.35 * (hi - lo), hi + 0.35 * (hi - lo))
    ax.set_yticks([lo, hi])
    ax.set_yticklabels([r'$\mu_{\min}$', r'$\mu_{\max}$'])
    ax.set_xlim(t[0], t[-1])
    ax.tick_params(axis='x', labelbottom=False)
    ax.spines['bottom'].set_visible(False)
    ax.tick_params(axis='x', length=0)


def sim_const(x0, t0, t1, mu, p=P, n=400):
    sol = solve_ivp(lambda t, y: H.rhs(y, mu, p), (t0, t1), x0, t_eval=np.linspace(t0, t1, n),
                    rtol=1e-10, atol=1e-12)
    return sol.t, sol.y


def bang_traj(x0, T, first, switches, n=1200, p=P):
    _, segs = H.simulate_bang(x0, T, first, switches, p=p, dense=True)
    t = np.linspace(0, T, n)
    X = np.empty((4, n))
    mu = np.empty(n)
    for i, s in enumerate(t):
        for (t0, t1, m, sol) in segs:
            if t0 <= s <= t1:
                X[:, i] = sol.sol(s)[:4]
                mu[i] = m
                break
    return t, X, mu


# ======================================================================= Fig 2
def fig2():
    fig = plt.figure(figsize=(W2, 4.6))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.28)

    # (a) equilibrium population vs constant senior mortality
    ax = fig.add_subplot(gs[0, 0])
    mus = np.linspace(0.05, 6, 300)
    crit = H.criterion(P)
    ax.axvspan(H.MU_MIN, H.MU_MAX, color=BAND, lw=0)
    ax.text(0.5 * (H.MU_MIN + H.MU_MAX), 0.02, 'admissible range', transform=ax.get_xaxis_transform(),
            ha='center', va='bottom', fontsize=6.5, color=INK2)
    for kS, c in zip([1.2, crit, 2.0, 2.5], GRAYS):
        p = dict(P, kS=kS)
        N = [H.equilibrium(m, p)[1:].sum() for m in mus]
        lw = 2.0 if kS == 2.0 else 1.2
        lab = (r'$\kappa_S=%.3g$' % kS) if kS != crit else r'$\kappa_S=\kappa_S^{c}=%.3f$' % crit
        ax.plot(mus, N, color=c, lw=lw, ls='--' if kS == crit else '-', label=lab)
    ax.legend(loc='upper right', frameon=False, handlelength=2.2, borderaxespad=0.2)
    ax.set_xlim(0, 6)
    ax.set_xlabel(r'Senior mortality $\mu_S$ (constant)')
    ax.set_ylabel(r'Equilibrium population $N^*$')
    grid(ax)
    panel_label(ax, 'a')

    # (b) Hydra region in the (kappa_A, kappa_S) plane
    ax = fig.add_subplot(gs[0, 1])
    kA = np.linspace(0.3, 5, 300)
    kc = np.array([H.criterion(dict(P, kA=v)) for v in kA])
    ax.fill_between(kA, kc, 5, color='#fde9b8', lw=0)
    ax.plot(kA, kc, color=INK, lw=1.4)
    ax.plot(kA, np.maximum(kA, P['kJ']), color=INK2, lw=0.8, ls=':')
    ax.plot(kA, np.minimum(kA, P['kJ']), color=INK2, lw=0.8, ls=':')
    ax.text(0.6, 4.3, 'Hydra effect\n' + r'($dN^*/d\mu_S>0$)', fontsize=7, color=INK)
    ax.text(3.3, 0.5, 'No Hydra effect', fontsize=7, color=INK)
    ax.text(3.55, 4.1, r'$\kappa_S=\max\{\kappa_J,\kappa_A\}$', fontsize=6.3, color=INK2, ha='right')
    ax.text(4.95, 1.08, r'$\kappa_S=\min\{\kappa_J,\kappa_A\}$', fontsize=6.3, color=INK2, ha='right')
    ax.plot([P['kA'], P['kA']], [1.0, 3.0], color=INK, lw=0.8, alpha=0.6)
    ax.plot(P['kA'], P['kS'], 'o', ms=5, mfc='white', mec=INK, mew=1.2)
    ax.annotate('Table 1', (P['kA'], P['kS']), xytext=(P['kA'] + 0.35, P['kS'] - 0.45), fontsize=6.5,
                arrowprops=dict(arrowstyle='-', color=INK2, lw=0.6))
    ax.set_xlim(0.3, 5)
    ax.set_ylim(0.3, 5)
    ax.set_xlabel(r'Adult consumption rate $\kappa_A$')
    ax.set_ylabel(r'Senior consumption rate $\kappa_S$')
    panel_label(ax, 'b')

    # (c, d) step responses
    for col, (m0, m1, lab) in enumerate([(H.MU_MIN, H.MU_MAX, 'c'), (H.MU_MAX, H.MU_MIN, 'd')]):
        sub = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, col], height_ratios=[1, 3.2], hspace=0.08)
        x0 = H.equilibrium(m0, P)
        t1, X1 = sim_const(x0, 0, 8, m1)
        t = np.concatenate([[-2, 0], t1])
        X = np.concatenate([np.tile(x0[:, None], 2), X1], axis=1)
        mu = np.where(t < 0, m0, m1)
        axc = fig.add_subplot(sub[0])
        control_strip(axc, t, mu)
        panel_label(axc, lab, dx=-0.24, dy=0.55)
        ax = fig.add_subplot(sub[1], sharex=axc)
        stacked(ax, t, X, ymax=6.2)
        ax.set_xlabel('Time $t$')
        ax.set_ylabel('Population')
        N = X[1:].sum(axis=0)
        ax.axhline(N[0], color=INK2, lw=0.6, ls='--')
    save(fig, 'fig2')


# ======================================================================= Fig 3
def fig3():
    T = 10.0
    fig = plt.figure(figsize=(W2, 4.7))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.28)
    trajs = {}
    for col, (key, lab, title) in enumerate([('eq25', 'a', r'Initial state $E^*(\mu_S=2.5)$'),
                                             ('far', 'b', r'Initial state far from equilibrium')]):
        c = RES['cases'][key]
        t, X, mu = bang_traj(np.array(c['x0']), T, c['first'], c['switches'])
        trajs[key] = (t, X, mu, c)
        sub = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, col], height_ratios=[1, 3.2], hspace=0.08)
        axc = fig.add_subplot(sub[0])
        control_strip(axc, t, mu)
        axc.set_title(title, loc='left', fontsize=7.5, color=INK)
        panel_label(axc, lab, dx=-0.24, dy=0.55)
        ax = fig.add_subplot(sub[1], sharex=axc)
        stacked(ax, t, X, ymax=13 if key == 'far' else 6.2)
        ax.set_xlabel('Time $t$')
        ax.set_ylabel('Population')

    # (c) switching function
    ax = fig.add_subplot(gs[1, 0])
    for key, ls, col in [('eq25', '-', INK), ('far', '--', INK2)]:
        c = RES['cases'][key]
        t, X, phi = H.costate_phi(np.array(c['x0']), T, c['first'], c['switches'])
        ax.plot(t, phi, ls=ls, color=col, lw=1.3)
    ax.set_yscale('symlog', linthresh=0.01, linscale=0.6)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.text(0.1, 0.075, r'from $E^*(2.5)$', fontsize=6.5, color=INK, va='bottom', ha='left')
    ax.text(2.3, -0.2, 'from far state', fontsize=6.5, color=INK2, va='top', ha='left')
    ax.text(0.99, 0.97, r'$\phi>0$: $\mu_S^*=\mu_{\max}$', transform=ax.transAxes, fontsize=6.5, color=INK2,
            ha='right', va='top')
    ax.text(0.55, 0.03, r'$\phi<0$: $\mu_S^*=\mu_{\min}$', transform=ax.transAxes, fontsize=6.5, color=INK2,
            ha='center', va='bottom')
    ax.set_ylim(-3, 0.4)
    ticks = [-1, -0.1, -0.01, 0, 0.01, 0.1]
    ax.set_yticks(ticks)
    ax.set_yticklabels(['-1', '-0.1', '-0.01', '0', '0.01', '0.1'])
    ax.minorticks_off()
    ax.set_xlim(0, T)
    ax.set_xlabel('Time $t$')
    ax.set_ylabel(r'Switching function $\phi=-p_S S$')
    grid(ax)
    panel_label(ax, 'c')

    # (d) total population: optimal vs constant controls, from E*(2.5)
    ax = fig.add_subplot(gs[1, 1])
    t, X, mu, c = trajs['eq25']
    x0 = np.array(c['x0'])
    tmax, Xmax = sim_const(x0, 0, T, H.MU_MAX, n=1200)
    tmin, Xmin = sim_const(x0, 0, T, H.MU_MIN, n=1200)
    ax.plot(tmin, Xmin[1:].sum(0), color=INK2, lw=1.1, ls=':')
    ax.plot(tmax, Xmax[1:].sum(0), color=INK2, lw=1.3)
    ax.plot(t, X[1:].sum(0), color=INK, lw=1.6)
    ax.text(4.0, Xmax[1:].sum(0)[-1] + 0.03, r'constant $\mu_{\max}$', fontsize=6.5, color=INK2, va='bottom')
    kpk = int(np.argmax(Xmin[1:].sum(0)))
    ax.text(tmin[kpk] + 0.35, Xmin[1:].sum(0)[kpk], r'constant $\mu_{\min}$', fontsize=6.5, color=INK2, va='center')
    ax.text(c['switches'][0] - 0.1, X[1:].sum(0).max(), 'optimal', fontsize=6.5, color=INK, ha='right', va='top')
    ax.axvline(c['switches'][0], color=INK2, lw=0.6, ls='--')
    ax.set_xlim(0, T)
    ax.set_xlabel('Time $t$')
    ax.set_ylabel('Total population $N$')
    grid(ax)
    panel_label(ax, 'd')
    save(fig, 'fig3')


# ======================================================================= Fig 4
def fig4():
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.4), gridspec_kw=dict(wspace=0.3))

    ax = axs[0]
    hz = RES['horizon']
    T = np.array([h['T'] for h in hz])
    g_opt = np.array([100 * (h['J_opt'] / h['J_max'] - 1) for h in hz])
    g_hyd = np.array([100 * (h['J_max'] / h['J_min'] - 1) for h in hz])
    ax.axhline(0, color=INK2, lw=0.6)
    ax.plot(T, g_hyd, 's--', color=INK2, ms=3)
    ax.plot(T, g_opt, 'o-', color=INK, ms=3)
    ax.text(T[-1], g_opt[-1] - 0.5, r'optimal vs constant $\mu_{\max}$', ha='right', va='top', fontsize=6.5, color=INK)
    ax.text(T[-1], g_hyd[-1] + 0.5, r'constant $\mu_{\max}$ vs constant $\mu_{\min}$', ha='right', va='bottom',
            fontsize=6.5, color=INK2)
    ax.set_xlabel('Horizon $T$')
    ax.set_ylabel('Relative gain in objective (%)')
    ax.set_xlim(0, T[-1] + 1)
    grid(ax)
    panel_label(ax, 'a')

    ax = axs[1]
    w = np.array([r['w'] for r in RES['weights']])
    arc = np.array([r['terminal_arc'] for r in RES['weights']])
    ax.plot(w, arc, 'o-', color=INK, ms=3)
    ax.set_xlabel(r'Weight of the final census $b/(a+b)$')
    ax.set_ylabel(r'Length of final $\mu_{\min}$ arc')
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(0, 1.1 * arc.max())
    grid(ax)
    panel_label(ax, 'b')
    save(fig, 'fig4')


# ======================================================================= Fig 5
def fig5():
    from matplotlib.colors import LinearSegmentedColormap
    PER = json.load(open(os.path.join(HERE, 'results_periodic.json')))
    fig = plt.figure(figsize=(W2, 4.9))
    gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.32)
    crit = H.criterion(P)

    # (a) long-run gain of the best periodic schedule vs kappa_S, and finite-horizon gain
    ax = fig.add_subplot(gs[0, 0])
    sw = PER['sweep']
    ks = np.array([s['kS'] for s in sw])
    gp = np.maximum(np.array([s['gain'] for s in sw]), 0.0)  # constant schedules are the limit d -> 0, 1
    kap = RES['kappa']
    ks2 = np.array([k['kS'] for k in kap])
    g10 = 100 * (np.array([k['J_opt'] for k in kap]) / np.array([max(k['J_max'], k['J_min']) for k in kap]) - 1)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.axvline(crit, color=INK2, lw=0.8, ls='--')
    ax.plot(ks2, g10, 's--', color=INK2, ms=3)
    ax.plot(ks, gp, 'o-', color=INK, ms=3)
    k = int(np.argmax(gp))
    ax.annotate('long run,\nbest periodic schedule', (ks[k], gp[k]), xytext=(2.05, 0.6), fontsize=6.5,
                color=INK, va='center', arrowprops=dict(arrowstyle='-', color=INK, lw=0.6))
    ax.text(ks2[-1], g10[-1] - 0.12, r'horizon $T=10$,' '\n' r'optimal schedule', ha='right', va='top', fontsize=6.5,
            color=INK2)
    ax.text(crit - 0.04, 0.98, r'$\kappa_S^{c}$', transform=ax.get_xaxis_transform(), ha='right', va='top',
            fontsize=6.5, color=INK2)
    ax.set_xlabel(r'Senior consumption rate $\kappa_S$')
    ax.set_ylabel('Gain over best constant schedule (%)')
    grid(ax)
    panel_label(ax, 'a')

    # (b) heat map at the threshold (all values are gains >= 0: sequential ramp)
    ax = fig.add_subplot(gs[0, 1])
    hm = PER['heat']
    taus, ds = np.array(hm['taus']), np.array(hm['ds'])
    G = 100 * (np.array(hm['avg']) / hm['best_static'] - 1)
    cmap = LinearSegmentedColormap.from_list('seq', ['#cce3fd', '#84b9f3', '#338ced', '#1b64be', '#0e3d7e'])
    im = ax.pcolormesh(taus, ds, G, cmap=cmap, vmin=0, vmax=G.max(), shading='nearest')
    cs = ax.contour(taus, ds, G, levels=[0.1, 0.2, 0.3, 0.4, 0.5], colors='white', linewidths=0.6)
    ax.clabel(cs, fontsize=5.5, fmt='%.1f')
    best = max(PER['sweep'], key=lambda r: r['gain'])
    ax.plot(best['tau'], best['d'], 'o', ms=5, mfc='white', mec=INK, mew=1.2)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cb.set_label('Long-run gain over best constant (%)', fontsize=6.5)
    cb.ax.tick_params(labelsize=6.5)
    ax.set_xlabel(r'Period $\tau$')
    ax.set_ylabel(r'Fraction of period at $\mu_{\max}$')
    ax.spines['top'].set_visible(True)
    ax.spines['right'].set_visible(True)
    panel_label(ax, 'b')

    # (c) long-horizon optimum at the threshold
    lg = PER['long']['30.0']
    T = 30.0
    t, X, mu = bang_traj(np.array(lg['x0']), T, lg['first'], lg['switches'], p=dict(P, kS=lg['kS']))
    sub = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 0], height_ratios=[1, 3.2], hspace=0.08)
    axc = fig.add_subplot(sub[0])
    control_strip(axc, t, mu)
    panel_label(axc, 'c', dx=-0.24, dy=0.55)
    ax = fig.add_subplot(sub[1], sharex=axc)
    stacked(ax, t, X, ymax=6.4)
    ax.set_xlabel('Time $t$')
    ax.set_ylabel('Population')

    # (d) fraction of horizon at mu_max (T = 10)
    ax = fig.add_subplot(gs[1, 1])
    nsw = np.array([len(kk['switches']) for kk in kap])
    ax.axvline(crit, color=INK2, lw=0.8, ls='--')
    ax.plot(ks2, [kk['frac_max'] for kk in kap], '-', color=INK, lw=1.2)
    for x_, y_, n_ in zip(ks2, [kk['frac_max'] for kk in kap], nsw):
        ax.plot(x_, y_, 'o', ms=3.5, mfc=INK if n_ <= 1 else 'white', mec=INK, mew=1)
    ax.text(2.0, 0.6, 'filled: at most one switch\nopen: several switches', fontsize=6.5, color=INK2)
    ax.set_xlabel(r'Senior consumption rate $\kappa_S$')
    ax.set_ylabel(r'Fraction of horizon at $\mu_{\max}$ ($T=10$)')
    ax.set_ylim(-0.05, 1.05)
    grid(ax)
    panel_label(ax, 'd')
    save(fig, 'fig5')


if __name__ == '__main__':
    fig2()
    fig3()
    fig4()
    fig5()
