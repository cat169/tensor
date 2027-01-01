"""读取 summary_joint 输出，绘制无截尾的诊断图。"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(sys.argv[1])
def read(name):
    return pd.read_csv(out / (name + '.csv'))

p = read('paths')
f = read('fits')
s = read('scan')
q = read('positions')
def finish(name):
    plt.tight_layout()
    plt.savefig(out / (name + '.png'), dpi=320, facecolor='white')
    plt.close()

def cdf(ax, series, label):
    y = np.sort(series.dropna())
    ax.plot(y, np.arange(1, len(y) + 1) / len(y), label=label)

def panels():
    return plt.subplots(1, 2, figsize=(10, 4))[1]

for key, label in [('eta', 'Relative energy'), ('epsilon', 'Direction consistency residual'), ('relative', 'Relative LS power')]:
    axes = plt.subplots(2, 4, figsize=(14, 6), sharey=True)[1]
    for ax, (snr, t) in zip(axes.flat, p.groupby('snr')):
        for scene in [1, 2]:
            mask = (t.scene == scene) & (t.truth == 1)
            if key != 'eta':
                mask &= t.active == 1
            cdf(ax, t.loc[mask, key], f'S{scene} true')
        cdf(ax, t.loc[t.category == 'FP', key], 'S2 false alarm')
        ax.set(xscale='log', title=f'{snr} dB', xlabel=label, ylabel='CDF')
    axes[0, 0].legend(fontsize=8)
    finish(key)

steps = [1, 5, 10, 20, 50, 75, 100]
axes = plt.subplots(2, 3, figsize=(12, 6))[1]
for i, key in enumerate(['eta', 'lambda']):
    for ax, snr in zip(axes[i], [-15, 0, 20]):
        for name, t in p[(p.scene == 2) & (p.snr == snr)].groupby('category'):
            med = t[[key + str(k) for k in steps]].median()
            ax.plot(steps, med, '.-', label=name)
        ax.set(yscale='log', title=f'S2, {snr} dB', xlabel='Iteration', ylabel='Median ' + key)
        ax.legend(fontsize=8)
finish('shrinkage')
for name, metrics in [('accuracy', ['correct']), ('rates', ['miss', 'fa'])]:
    axes = plt.subplots(len(metrics), 2, figsize=(11, 4 * len(metrics)), squeeze=False)[1]
    for row, metric in zip(axes, metrics):
        for scene, ax in enumerate(row, 1):
            for snr, t in s[(s.scene == scene) & (s.split == 'test')].groupby('snr'):
                ax.semilogx(t.threshold, t[metric], label=f'{snr} dB')
            ax.axvline(1e-6, color='k', ls=':')
            ax.set(title=f'S{scene}', ylabel=metric, xlabel='Energy threshold')
            if scene == 1 and metric == 'fa':
                ax.text(.5, .5, 'Undefined: no absent RIS', transform=ax.transAxes, ha='center')
            else:
                ax.legend(fontsize=7, ncol=2)
    finish(name)

for name in ['rmse', 'cdf']:
    for scene, ax in enumerate(panels(), 1):
        for method, t in f[f.scene == scene].groupby('method'):
            if name == 'cdf':
                cdf(ax, t.error, method)
                ax.set(xscale='log', xlabel='Error (m)', ylabel='CDF')
            else:
                a = q[(q.scene == scene) & (q.status == 'all') & (q.method == method)]
                ax.semilogy(a.snr, a.rmse, '.-', label=method)
        if name == 'rmse':
            ax.semilogy(a.snr, a.peb, 'k--', label='PEB')
            ax.set(xlabel='SNR (dB)', ylabel='RMSE (m)')
        ax.set_title(f'S{scene}')
        ax.legend()
    finish(name)
axes = plt.subplots(2, 3, figsize=(12, 7))[1]
for ax, (method, t) in zip(axes.flat, f.groupby('method')):
    for scene, g in t.groupby('scene'):
        ax.scatter(g.initial, g.error, s=2, alpha=.4, label=f'S{scene}')
    ax.set(xscale='log', yscale='log', xlabel='Initial error (m)', ylabel='Final error (m)', title=method)
    ax.legend()
finish('initial')
fig = plt.figure(figsize=(15, 5))
for i, (trial, t) in enumerate(read('focus_fits').groupby('trial'), 1):
    ax = fig.add_subplot(1, 3, i, projection='3d')
    g = p[(p.scene == 2) & (p.snr == 20) & (p.trial == trial) & (p.active == 1)]
    for _, r in g.iterrows():
        ax.scatter(r.px, r.py, r.pz, marker='x', color='red' if not r.truth else 'blue')
        ax.text(r.px, r.py, r.pz, f'R{r.ris}')
    ax.scatter(-50, -6, 1.5, marker='*', s=100, color='black', label='UE')
    for _, r in t.iterrows():
        ax.plot([r.ix, r.x], [r.iy, r.y], [r.iz, r.z], '.-', label=r.method)
    ax.set(title=f'S2 20 dB #{trial}', xlabel='x (m)', ylabel='y (m)', zlabel='z (m)')
    ax.legend(fontsize=7)
finish('focus')
