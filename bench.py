#!/usr/bin/env python3
"""Serial reproduction harness. See README.md. GPL-3.0-only, dIHlHIb, 2026."""
from pathlib import Path
import hashlib
import json
import os
import re
import resource
import shutil
import subprocess
import time
from collections import Counter


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def patterns(raw):
    """PHYLIP sequential blocks, no interleaving. Preserve row order."""
    lines = iter(x for x in raw.splitlines() if x.strip())
    for line in lines:
        n, length = map(int, line.split())
        names, seqs = zip(*(next(lines).split() for _ in range(n)))
        assert len(set(names)) == n and all(len(s) == length for s in seqs)
        weights = Counter(zip(*seqs))
        yield f'{n} {len(weights)} P'
        for name, row in zip(names, zip(*weights)):
            yield name + '  ' + ''.join(row)
        yield ' '.join(map(str, weights.values()))


def inputs(work, case, data, example, bv=None, encoding='raw', **changes):
    work.mkdir(parents=True)
    ctl = dict(seed=1, seqfile='seqs.txt', treefile='main.trees', outfile='out.txt',
               mcmcfile='mcmc.txt', checkpoint=0, seqtype=2, noisy=1,
               usedata='2 in.BV 3', ndata=1, clock=2, model=0, alpha=0, ncatG=1,
               cleandata=0, BDparas='1 1 0.1 M', rgene_gamma='2 20 1',
               sigma2_gamma='1 10 1', print=1, burnin=2000, sampfreq=10, nsample=1000)
    if case == 'small':
        raw = (example/'mtCDNApri123.txt').read_text()
        tree = (example/'mtCDNApri.trees').read_text()
        ctl.update(seed=12345, seqtype=0, ndata=3, model=4, alpha=1, ncatG=5,
                   RootAge="'<1.0'", kappa_gamma='6 2', alpha_gamma='1 1',
                   nsample=20000)
    else:
        assert case in ('one', 'four')
        key = 'unpartitioned' if case == 'one' else 'partitioned'
        raw = (data/(key+'_alignment.phy')).read_text()
        tree = (data/'standard_calibration_input.txt').read_text()
        bv = data/(key+'.in.BV')
        ctl.update(ndata=1 if case == 'one' else 4)
        if encoding in ('tags', 'historical'):
            names = re.findall(r'[(,]\s*([A-Za-z][\w.\-]*)', re.sub("'[^']*'", '', tree))
            assert len(set(names)) == len(names) == 177
            raw = ('177 4\n' + ''.join(n+'  TCAG\n' for n in names)+'\n')*ctl['ndata']
            if encoding == 'historical':
                ctl['seqtype'] = 0
    ctl.update(changes)
    if encoding == 'patterns':
        raw = '\n'.join(patterns(raw))+'\n'
    (work/'seqs.txt').write_text(raw)
    (work/'main.trees').write_text(tree)
    if str(ctl['usedata']).startswith('2'):
        shutil.copyfile(bv, work/'in.BV')
    (work/'mcmctree.ctl').write_text(''.join(f'{k} = {v}\n' for k, v in ctl.items()))
    return ctl


def run(work, exe, ctl, active, baseml=None, request=None):
    """Time the entire executable and any children, without a shell wrapper."""
    if request is None:
        request = active
    env = dict(os.environ, PAML_INCREMENTAL='1' if request else '0',
               TMPDIR=str(work.resolve()), HOME=str(work.resolve()), LC_ALL='C')
    if request == 'unset':
        env.pop('PAML_INCREMENTAL')
    if baseml:
        env['PATH'] = str(baseml.resolve().parent)+os.pathsep+env['PATH']
    files = {p.name: sha(p) for p in work.iterdir() if p.is_file()}
    rec = dict(exe=exe.name, binary=sha(exe), active=active, request=request, control=ctl,
               inputs=files, start=time.time(), load=os.getloadavg(), nice=os.getpriority(0, 0))
    with (work/'screen').open('wb') as log:
        start = time.monotonic()
        proc = subprocess.Popen([str(exe.resolve()), 'mcmctree.ctl'], cwd=work, env=env,
                                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(proc.pid, 0)
        wall = time.monotonic()-start
        proc.returncode = os.waitstatus_to_exitcode(status)
    rec.update(wall=wall, user=usage.ru_utime, system=usage.ru_stime,
               cpu=usage.ru_utime+usage.ru_stime, rss=usage.ru_maxrss, status=proc.returncode)
    screen = (work/'screen').read_text(errors='replace')
    rec.update(off=[x for x in screen.splitlines() if 'incremental mode off:' in x],
               enabled='Incremental Taylor likelihood enabled' in screen,
               drift=re.findall(r'Maximum relative Taylor drift = (\S+)', screen),
               patterns=re.findall(r'(\d+ patterns, \w+)', screen))
    for name in ('mcmc.txt','FigTree.tre','out.BV','flags.bin','state.bin','lnL.bin'):
        p = work/name
        if p.is_file():
            rec[name] = sha(p)
    (work/'result.json').write_text(json.dumps(rec, indent=2)+'\n')
    print(work.name, rec['status'], 'wall %.4f CPU %.4f'%(wall,rec['cpu']),
          rec['patterns'], rec['drift'], flush=True)
    if proc.returncode or 'Resetting lnL' in screen or rec['enabled'] != active:
        raise ValueError(screen[-600:])
    assert screen.count('Incremental Taylor likelihood enabled') == int(active)
    assert len(rec['drift']) == int(active)
    assert len(rec['off']) == int(request is True and not active), rec['off']
    if str(ctl['usedata']) == '3':
        assert (work/'out.BV').read_bytes().count(b'Hessian') == ctl['ndata']
    elif ctl['print']:
        with (work/'mcmc.txt').open() as f:
            assert next(f).startswith('Gen')
            for i, line in enumerate(f):
                expected = 1 if i == 0 else (i+int(ctl['sampfreq']==1))*ctl['sampfreq']
                assert int(line.split()[0]) == expected
                assert not re.search(r'\b(nan|inf)\b',line,re.I)
            assert expected == ctl['nsample']*ctl['sampfreq']
        assert (work/'FigTree.tre').stat().st_size > 0
    return rec
