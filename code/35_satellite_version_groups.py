#!/usr/bin/env python3
"""Group comparison (Uttar Pradesh against the rest of India) repeated with the earlier satellite version (V5.GL.06), and the
share of the station decline that the satellite estimate does not show. Added 5 December 2026 for the revised manuscript
(Supplementary material S1.8, Table S1.9; Sections 4.1 and 6).

Same estimator as code/11_national_series.py: within station x calendar-month cells, year effects relative to the
2016-2019 mean, city bootstrap (2,000 draws). Run on (a) each version's own station-months and (b) the station-months
present in both versions. Share not shown = log change in the ratio / log change at the station (2023-2024 mean).

Run:  python code/35_satellite_version_groups.py   (needs only data/derived/; about 5 minutes)
Outputs: results/satellite_versions.csv, results/satellite_versions.md
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import *
from common import paired
OUTDIR = os.environ.get('OUTDIR', str(RESULTS))
import numpy as np, pandas as pd

YEARS = list(range(2016, 2025)); BASE = [2016, 2017, 2018, 2019]; NB = 2000
rng = np.random.default_rng(20261202)

def blocks(g, ycol):
    g = g.dropna(subset=[ycol])
    X = np.zeros((len(g), len(YEARS))); X[np.arange(len(g)), g.y.values - YEARS[0]] = 1.0
    cell = g.station_id + '_' + g.mo.astype(str)
    yv = g[ycol].values - g.groupby(cell)[ycol].transform('mean').values
    Xd = X - pd.DataFrame(X).groupby(cell.values).transform('mean').values
    Xd = Xd[:, [i for i, y in enumerate(YEARS) if y != 2019]]
    return {c: (Xd[ix].T @ Xd[ix], Xd[ix].T @ yv[ix]) for c, ix in g.groupby('citykey').indices.items()}

def solve(A, b):
    full = np.insert(np.linalg.lstsq(A, b, rcond=None)[0], YEARS.index(2019), 0.0)
    return full - full[[YEARS.index(y) for y in BASE]].mean()

def two_year(g, col, ix_draws):
    bl = blocks(g, col); keys = sorted(bl)
    A = np.array([bl[k][0] for k in keys]); B = np.array([bl[k][1] for k in keys])
    est = solve(A.sum(0), B.sum(0)); i = [YEARS.index(2023), YEARS.index(2024)]
    dr = np.array([solve(A[ix].sum(0), B[ix].sum(0))[i].mean() for ix in ix_draws(len(keys))])
    return est[i].mean(), dr

rows = []
v6, v5 = paired('v6'), paired('v5')
both = v6[['station_id', 'ym']].merge(v5[['station_id', 'ym']])
sets = {'V6.GL.03, own station-months': v6, 'V5.GL.06, own station-months': v5,
        'V6.GL.03, common station-months': v6.merge(both), 'V5.GL.06, common station-months': v5.merge(both)}
for name, m in sets.items():
    m = m.copy(); m['citykey'] = m.state + '/' + m.city.fillna(m.station_id)
    m['l_st'] = np.log(m.cpcb); m['l_ref'] = np.log(m.sat_pm25); m['l_ratio'] = m.l_st - m.l_ref
    res = {}
    for grp, mask in [('Uttar Pradesh', m.state == 'Uttar Pradesh'), ('Rest of India', m.state != 'Uttar Pradesh')]:
        g = m[mask]; ncity = g.citykey.nunique()
        draws = [rng.integers(0, ncity, ncity) for _ in range(NB)]
        out = {}
        for s in ['l_st', 'l_ref', 'l_ratio']:
            out[s] = two_year(g, s, lambda n: draws)
        res[grp] = out
        sh = out['l_ratio'][0] / out['l_st'][0]; shd = out['l_ratio'][1] / out['l_st'][1]
        rows.append({'set': name, 'group': grp, 'stations': g.station_id.nunique(), 'station_months': len(g),
                     'station_pct': 100*np.expm1(out['l_st'][0]), 'satellite_pct': 100*np.expm1(out['l_ref'][0]),
                     'ratio_pct': 100*np.expm1(out['l_ratio'][0]), 'ratio_lo': 100*np.expm1(np.percentile(out['l_ratio'][1], 2.5)),
                     'ratio_hi': 100*np.expm1(np.percentile(out['l_ratio'][1], 97.5)),
                     'share_not_shown_pct': 100*sh, 'share_lo': 100*np.percentile(shd, 2.5), 'share_hi': 100*np.percentile(shd, 97.5)})
    # difference in ratio change, percentage points (independent bootstraps by group)
    d_est = 100*np.expm1(res['Uttar Pradesh']['l_ratio'][0]) - 100*np.expm1(res['Rest of India']['l_ratio'][0])
    d_dr = 100*np.expm1(res['Uttar Pradesh']['l_ratio'][1]) - 100*np.expm1(res['Rest of India']['l_ratio'][1])
    rows.append({'set': name, 'group': 'Uttar Pradesh minus rest (points)', 'ratio_pct': d_est,
                 'ratio_lo': np.percentile(d_dr, 2.5), 'ratio_hi': np.percentile(d_dr, 97.5)})
    print(name, 'done', flush=True)

r = pd.DataFrame(rows); os.makedirs(OUTDIR, exist_ok=True); r.round(2).to_csv(os.path.join(OUTDIR, 'satellite_versions.csv'), index=False)
f = lambda v: ('' if pd.isna(v) else f'{v:+.0f}'.replace('-', '−'))
L = ['# Satellite versions and the share of the station decline not shown by the satellite estimate', '',
     '2023–2024 against 2016–2019. Station-month and city bootstrap as in Section 3.1. Share not shown = log change of the station-to-satellite ratio divided by the log change at the station.', '',
     '| Set | Group | Stations | Station | Satellite | Station against satellite (95%) | Share not shown (95%) |', '|---|---|---|---|---|---|---|']
for _, x in r.iterrows():
    if x.group.startswith('Uttar Pradesh minus'):
        L.append(f'| {x.set} | {x.group} | | | | {f(x.ratio_pct)} ({f(x.ratio_lo)} to {f(x.ratio_hi)}) | |')
    else:
        L.append(f'| {x.set} | {x.group} | {int(x.stations)} | {f(x.station_pct)}% | {f(x.satellite_pct)}% | {f(x.ratio_pct)}% ({f(x.ratio_lo)}% to {f(x.ratio_hi)}%) | {f(x.share_not_shown_pct).lstrip('+')}% ({f(x.share_lo).lstrip('+')}% to {f(x.share_hi).lstrip('+')}%) |')
open(os.path.join(OUTDIR, 'satellite_versions.md'), 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
