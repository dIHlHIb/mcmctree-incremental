"""Regression cases for reproduce.py test. GPL-3.0-only, dIHlHIb, 2026."""
import os
import re
import shutil
import subprocess

from audit import compare


def tip_dates(work):
    # Synthetic sampling dates, for exercising the stock fallback only.
    names = 'human chimpanzee bonobo gorilla orangutan sumatran gibbon'.split()
    for file in ('seqs.txt', 'main.trees', 'in.BV'):
        path = work/file
        text = path.read_text()
        if file == 'main.trees':
            text = re.sub(r"'[^']*'", '', text)
        for n, name in enumerate(names):
            text = text.replace(name, name + '_' + str(2000 + n))
        path.write_text(text)


def shared_ages(work):
    tree = work/'main.trees'
    text = tree.read_text().replace("'>.06<.08'", "'#1 B(.06,.08)'")
    tree.write_text(text.replace('(orangutan, sumatran)', '(orangutan, sumatran) #1'))


def tests(base, out, one):
    env = dict(os.environ, PAML_INCREMENTAL='1')
    subprocess.run([base/'unit'], env=env, cwd=out, check=True)
    for kind in ('absolute', 'relative'):
        c = subprocess.run([base/'unit', kind], env=env, cwd=out,
                           capture_output=True, text=True)
        expected = 'incremental Taylor ' + kind + ' drift at locus 1:'
        print(c.stdout.strip(), c.stderr.strip(), 'exit', c.returncode)
        assert c.returncode == 1 and expected in c.stderr
        assert 'runtime error:' not in c.stderr and 'AddressSanitizer' not in c.stderr
    for clock in (2, 3):
        for k in range(4):
            tag = f'clock{clock}-transform{k}'
            opts = dict(usedata=f'2 in.BV {k}', clock=clock, burnin=500, nsample=1000,
                        sampfreq=10, seed=17+k, BayesFactorBeta=.5 if k == 1 else 1)
            if k == 2:
                opts['rgene_gamma'] = '2 20 1 1'
            one(tag+'-a', 'ref', 'small', False, **opts)
            one(tag+'-b', 'audit', 'small', True, **opts)
            compare(out/(tag+'-a'), out/(tag+'-b'))

    def resume(work):
        shutil.copyfile(out/'checkpoint-a/run.ckpt', work/'run.ckpt')

    def summarize(work):
        shutil.copyfile(out/'disabled-a/mcmc.txt', work/'mcmc.txt')

    def fallback(name, reason=None, request=True, prepare=None, **opts):
        kw = dict(burnin=0, nsample=120, sampfreq=1, prepare=prepare, **opts)
        one(name+'-a', 'stock', 'small', False, **kw)
        rec = one(name+'-b', 'fast', 'small', False, request=request, **kw)
        expected = ['incremental mode off: '+reason] if reason else []
        assert rec['off'] == expected, (name, rec['off'])
        print(name, rec['off'] or 'silent')
        compare(out/(name+'-a'), out/(name+'-b'))

    fallback('disabled', request=False)
    fallback('unset', request='unset')
    fallback('prior', 'requires usedata = 2', usedata=0)
    fallback('exact', 'requires usedata = 2', usedata=1)
    fallback('strict', 'requires clock = 2 or 3', clock=1)
    fallback('checkpoint', 'checkpointing or resuming', checkpoint='1 0.5 run.ckpt')
    fallback('resume', 'checkpointing or resuming', checkpoint='2 0.5 run.ckpt', prepare=resume)
    fallback('summary', 'summary only', print=-1, prepare=summarize)
    fallback('tip', 'tip dates', TipDate='1 1000', RootAge="'>.1<1.0'", prepare=tip_dates)
    fallback('shared', 'shared node ages', duplication=1, prepare=shared_ages)
    fallback('fossil', 'fossil-error model', fossilerror='1 9 2')
    fallback('multiple', 'requires usedata = 2', usedata=0, clock=1, checkpoint=1)
    # usedata=3 exits before sampling. BASEML self-seeds, so check matrix
    # generation and the single explanatory line, not equality of new matrices.
    rec = one('matrix', 'fast', 'small', False, request=True, usedata=3)
    assert rec['off'] == ['incremental mode off: requires usedata = 2']
    print('matrix', rec['off'])
