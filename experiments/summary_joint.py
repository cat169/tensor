"""从 run_joint 输出目录生成诊断表。参数为批次目录。"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import loadmat

out = Path(sys.argv[1])
keys = 'scene snr trial seed missed false_alarm peb'.split()
steps = [1, 5, 10, 20, 50, 75, 100]
pc = keys + 'ris truth active a b c d energy eta db precision ratio noise power_noise'.split()
pc += [f'{q}{i}' for q in ['eta', 'lambda'] for i in steps]
pc += 'real imag gain2 power relative ue x z ns epsilon positive px py pz distance info score_u score_d score_c'.split()
fc = keys + 'method bx by bz ix iy iz x y z dx dy dz initial error start end target flag steps calls behind ms wraps changes'.split()
data = [loadmat(f, variable_names=['paths', 'fits', 'seconds']) for f in sorted(out.glob('scene*.mat'))]
assert len(data) == 16
print('seconds', sum(float(a['seconds'].item()) for a in data))
p = pd.DataFrame(np.vstack([a['paths'] for a in data]), columns=pc)
f = pd.DataFrame(np.vstack([a['fits'] for a in data]), columns=fc)
f.method = f.method.map(dict(enumerate('ABCDEF', 1)))
for t in (p, f):
    t[keys[:-1]] = t[keys[:-1]].astype(int)
    t.sort_values(keys[:3], inplace=True)
p[['ris', 'truth', 'active']] = p[['ris', 'truth', 'active']].astype(int)
assert np.array_equal(p.eta > 1e-6, p.active)
p['category'] = np.array(['TN', 'FP', 'FN', 'TP'])[2 * p.truth + p.active]
f['status'] = np.array(['correct', 'fp', 'miss', 'both'])[2 * (f.missed > 0).astype(int) + (f.false_alarm > 0).astype(int)]
def save(df, name):
    df.to_csv(out / (name + '.csv'), index=False, float_format='%.12g')

save(p, 'paths')
save(f, 'fits')
# 分位数用次序统计量，保留负无穷的 dB 值
g = p.groupby(['scene', 'snr', 'ris', 'category'])
stats = []
for col in pc[10:]:
    q = g[col].quantile([0, .01, .05, .5, .95, .99, 1], interpolation='nearest').unstack()
    q.columns = 'min p1 p5 median p95 p99 max'.split()
    stats.append(q.assign(metric=col, count=g[col].count(), size_group=g.size()).reset_index())
save(pd.concat(stats), 'distributions')

rows = []
for (scene, snr, method), group in f.groupby(['scene', 'snr', 'method']):
    for status in ['all', 'correct', 'fp', 'miss', 'both']:
        t = group if status == 'all' else group[group.status == status]
        e = t.error
        rows.append([scene, snr, method, status, len(t), np.sqrt((e**2).mean()), np.sqrt((t.peb**2).mean()),
                     *e.quantile([.5, .9, .95, .99, 1]), *[(e > a).mean() for a in [.5, 1, 5, 10]],
                     (~np.isfinite(e)).mean(), (t.flag <= 0).mean(), t.behind.mean(), t.ms.mean()])
save(pd.DataFrame(rows, columns='scene snr method status n rmse peb median p90 p95 p99 max gt05 gt1 gt5 gt10 failed nonpositive behind ms'.split()), 'positions')

# 同一编号跨场景和信噪比分组。无正例或无负例时记 NaN。
def rate(a):
    return a.mean() if a.size else np.nan

rows = []
for (scene, snr), t in p.groupby(['scene', 'snr']):
    assert np.array_equal(t.ris.values, np.tile(np.arange(1, 6), 500))
    for split, mask in [('all', t.trial > 0), ('train', t.trial <= 250), ('test', t.trial > 250)]:
        truth = t.truth[mask].values.reshape(-1, 5).astype(bool)
        eta = t.eta[mask].values.reshape(-1, 5)
        for threshold in 10. ** np.arange(-8, -.99, .25):
            active = eta > threshold
            diff = active.sum(1) - truth.sum(1)
            rows.append([scene, snr, split, threshold, (active == truth).all(1).mean(),
                         rate(active[~truth]), rate(~active[truth]), (diff == 0).mean(), (diff > 0).mean(),
                         (diff < 0).mean(), *[rate(a[b]) for m in (truth, ~truth) for a, b in zip(active.T, m.T)]])
scan = pd.DataFrame(rows, columns='scene snr split threshold correct fa miss rank over under pd1 pd2 pd3 pd4 pd5 fa1 fa2 fa3 fa4 fa5'.split())
save(scan, 'scan')
train = scan[scan.split == 'train'].groupby('threshold').correct.mean()
print('training candidate', train.idxmax(), train.max())
focus = (p.scene == 2) & (p.snr == 20) & p.trial.isin([184, 273, 287])
save(p[focus], 'focus_paths')
save(f[(f.scene == 2) & (f.snr == 20) & f.trial.isin([184, 273, 287])], 'focus_fits')
# 每个异常观测一行，同一初值处计算虚警路径对角信息迹占比。
info = p.assign(false_info=p['info'].where(p.category == 'FP', 0)).groupby(keys[:3])[['info','false_info']].sum()
wide = f.pivot(index=keys[:3], columns='method', values='error')
a = f[(f.method == 'A') & (f.error > 1)].set_index(keys[:3])
save(a.join(wide).join((info.false_info / info['info']).rename('fp_share')).reset_index(), 'outliers')
