#!/usr/bin/env python3
"""Extra size and root-placement regressions. GPL-3.0-only, dIHlHIb, 2026."""
from pathlib import Path
import argparse

from audit import compare
from bench import run


def fixture(work, n, clock):
    """A dense negative definite test quadratic. No biological meaning."""
    work.mkdir(parents=True)
    names = [f'taxon{i}' for i in range(n)]

    def clade(taxa, lengths=False):
        stem = ':0.04' if lengths else ''
        if len(taxa) == 1:
            return taxa[0]+stem
        i = len(taxa)//2
        return '('+clade(taxa[:i], lengths)+','+clade(taxa[i:], lengths)+')'+stem

    # Place the root either next to a leaf or between internal nodes.
    cut = 1 if clock == 2 else n//2
    left, right = names[:cut], names[cut:]
    root = '('+clade(left)+','+clade(right)+')'
    if cut == 1:
        halves = [right[:len(right)//2], right[len(right)//2:], left]
    else:
        halves = [left[:cut//2], left[cut//2:], right]
    unrooted = '('+','.join(clade(t, True) for t in halves)+')'
    (work/'main.trees').write_text(f'{n} 1\n{root};\n')
    (work/'seqs.txt').write_text(f'{n} 4\n'+''.join(t+'  TCAG\n' for t in names))
    m = 2*n-3
    with (work/'in.BV').open('w') as out:
        print(n, unrooted+';', sep='\n', file=out)
        print('0.04 '*m, file=out)
        print('0 '*m, file=out)
        print('Hessian', file=out)
        for i in range(m):
            print(' '.join('-10000' if i == j else str((i+j)%7 - 3)
                           for j in range(m)), file=out)
    ctl = dict(seed=73, seqfile='seqs.txt', treefile='main.trees', outfile='out.txt',
               mcmcfile='mcmc.txt', checkpoint=0, seqtype=0, noisy=1, usedata='2 in.BV 3',
               ndata=1, clock=clock, RootAge="'>.25<1.0'", model=0, alpha=0, ncatG=1,
               cleandata=0, BDparas='1 1 0.1 M', rgene_gamma='2 20 1',
               sigma2_gamma='1 10 1', print=1, burnin=0, sampfreq=1, nsample=120)
    (work/'mcmctree.ctl').write_text(''.join(f'{k} = {v}\n' for k,v in ctl.items()))
    return ctl


def test(base, dest):
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    for n in (7, 12, 40, 100, 250):
        for clock in (2, 3):
            pair = dest/f'n{n}-clock{clock}'
            print(pair.name)
            for label, exe in [('a','ref'), ('b','audit')]:
                work = pair/label
                ctl = fixture(work, n, clock)
                run(work, base/exe, ctl, label == 'b')
            compare(pair/'a', pair/'b')
    print('PASS')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bin', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    test(args.bin, args.out)
