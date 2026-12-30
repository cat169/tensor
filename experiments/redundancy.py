"""离线汇总 B 组，阈值只用于标记候选案例。"""
import csv
import sys
from pathlib import Path
from statistics import median

folder = Path(sys.argv[1])
with (folder / 'columns.csv').open() as f:
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]

with (folder / 'redundancy.csv').open('w', newline='') as f:
    out = csv.writer(f)
    out.writerow(['Round', 'Agreement', 'Duplicate', 'Split',
                  'ExtraLambda', 'ExtraEnergy', 'ExtraTensor',
                  'MatchedLambda', 'MatchedEnergy', 'MatchedTensor'])
    for step in sorted(set(r['Round'] for r in rows)):
        current = [r for r in rows if r['Round'] == step]
        extra = [r for r in current if r['Path'] == 6]
        matched = [r for r in current if r['Path'] != 6]
        duplicate = [r for r in extra if r['Similarity'] >= .9 and r['PairCos'] >= .9]
        split = [r for r in duplicate if r['After'] < r['Before']
                 and min(r['Projection'], r['MatchedProjection']) >= .1]
        out.writerow([int(step), sum(r['MaxLambda'] for r in extra)/len(extra),
                      len(duplicate), len(split)] +
                     [median(r[k] for r in group) for group in (extra, matched)
                      for k in ('Lambda', 'Energy', 'TensorEnergy')])
        print(int(step), [int(r['Trial']) for r in split])
