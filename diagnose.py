"""Screen saved age samples for poor mixing. dIHlHIb, 2026. GPL-3.0-only."""
from pathlib import Path
from statistics import fmean, median, variance
import csv
import json
import math
import sys


def ips(x):
    """Geyer's initial positive sequence, biased autocovariances, stop at n/2."""
    n = len(x)
    mu = fmean(x)
    y = [v-mu for v in x]
    dot = getattr(math, 'sumprod', lambda x,y:sum(a*b for a,b in zip(x,y)))
    denom = dot(y,y)
    if not denom:
        return 0.
    def rho(lag):
        return dot(y[:n-lag],y[lag:])/denom
    tau = -1.
    for k in range(0,n//2-1,2):
        r = rho(k)+rho(k+1)
        if r <= 0:
            break
        tau += 2*r
    return n/tau if tau>0 else float('nan')


def split_rhat(xs):
    """Classical split R-hat, no rank normalization or folding."""
    n = len(xs[0])//2
    halves = [v for x in xs for v in (x[:n],x[-n:])]
    w = fmean(variance(y) for y in halves)
    return math.sqrt((n-1)/n+variance(map(fmean,halves))/w) if w else math.inf


def read(folder):
    rec = json.loads((folder/'result.json').read_text())
    ctl = rec['control']
    with (folder/'mcmc.txt').open() as f:
        header = next(f).split()
        names = [h for h in header if h.startswith('t_n')]
        assert header[1:1+len(names)] == names
        ages = {name:[] for name in names}
        for row in f:
            fields = row.split()
            # PAML also saves round 1 when the requested spacing exceeds 1.
            if int(fields[0])%ctl['sampfreq']:
                continue
            for name,v in zip(names,fields[1:]):
                ages[name].append(float(v))
        assert names and all(len(xs)==ctl['nsample'] for xs in ages.values())
    return ages, rec


def summarize(folders):
    tables, records = zip(*(read(p) for p in folders))
    assert all(t.keys()==tables[0].keys() for t in tables)
    assert len({r['control']['nsample'] for r in records})==1
    if len(records)>1:
        assert len({r['control']['seed'] for r in records})==len(records)
        assert len({json.dumps({k:v for k,v in r['control'].items() if k!='seed'},sort_keys=True)
                    for r in records})==1
    rhats = {name:split_rhat([t[name] for t in tables]) for name in tables[0]}
    for folder, t, rec in zip(folders,tables,records):
        rows = []
        for name,x in t.items():
            y = sorted(x)
            n = len(y)
            rows.append((name, fmean(x), y[int(n*.025)], y[int(n*.975)], ips(x), rhats[name]))
        with (folder/'ages.csv').open('w',newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['node','mean','q025','q975','ess_ips','split_rhat'])
            writer.writerows(rows)
        worst = min(rows,key=lambda r:r[4])
        print(folder.name,'draws',n,'nodes',len(rows),'root',rows[0][:4],
              'min ESS',worst[4],worst[0],'median ESS',median(r[4] for r in rows),
              'min ESS / CPU hour (whole process)',worst[4]*3600/rec['cpu'])
    print('largest split R-hat',max(rhats.values()),max(rhats,key=rhats.get),
          'above 1.01',sum(v>1.01 for v in rhats.values()))
    if len(tables)==2:
        print('max relative difference in mean (vs first)',
              max((abs(fmean(tables[1][k])/fmean(tables[0][k])-1),k) for k in tables[0]))


if __name__ == '__main__':
    summarize([Path(p) for p in sys.argv[1:]])
