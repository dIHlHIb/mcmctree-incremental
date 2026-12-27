"""Optional instrumentation in separate builds. GPL-3.0-only. dIHlHIb, 2026."""
from pathlib import Path
import hashlib
import json
import math
import struct
import sys


def instrument(src, dst):
    s = src.read_text()
    loop = '   for (ir = -mcmc.burnin; ir < mcmc.sampfreq*mcmc.nsample; ir++) {'
    start = s.index(loop, s.index('printf("\\nStarting MCMC (np = %d)'))
    end = s.index('   }  /* for(ir) */', start)
    before = r'''
   extern unsigned int z_rndu, w_rndu;
   FILE *flags = zfopen("flags.bin", "wb");
   FILE *states = zfopen("state.bin", "wb");
   FILE *scores = zfopen("lnL.bin", "wb");
   if (mcmc.print != 1 || mcmc.usedata != 2 || com.clock < 2) zerror("audit mode");
   printf("\nAudit: %d slots, %d collected, %d rates\n", mcmc.nsteplength, com.np,
          (stree.nnode - 1) * data.ngene);
'''
    after = r'''
      if (fwrite(mcmc.accept, 1, mcmc.nsteplength, flags) != mcmc.nsteplength ||
          fwrite(x, sizeof(double), com.np, states) != com.np ||
          fwrite(&z_rndu, sizeof(unsigned), 1, states) != 1 ||
          fwrite(&w_rndu, sizeof(unsigned), 1, states) != 1 ||
          fwrite(&lnL, sizeof(double), 1, scores) != 1) zerror("audit write");
      for (int h = 0; h < stree.nnode; h++)
         if (h != stree.root &&
             fwrite(stree.nodes[h].rates, sizeof(double), data.ngene, states) != data.ngene)
            zerror("audit rate write");
   }
   if (fclose(flags) || fclose(states) || fclose(scores)) zerror("audit close");
'''
    dst.write_text(s[:start] + before + s[start:end] + after + s[end+len('   }  /* for(ir) */'):])


def summary(path):
    h = hashlib.sha256()
    with (path/'out.txt').open('rb') as f:
        for line in f:
            if not line.startswith(b'Time used:'):
                h.update(line)
    return h.hexdigest()


def compare(a, b):
    rec, other = (json.loads((p/'result.json').read_text()) for p in (a,b))
    assert rec['inputs'] == other['inputs'] and not rec['status'] and not other['status']
    ctl = rec['control']
    rounds = ctl['burnin']+ctl['nsample']*ctl['sampfreq']
    print(a.name, b.name, rounds, 'rounds')
    for name in ['mcmc.txt', 'FigTree.tre']:
        assert rec[name] == other[name], name
        assert (a/name).read_bytes() == (b/name).read_bytes(), name
        print(name, rec[name])
    digest = summary(a)
    assert digest == summary(b), 'out.txt outside timing lines'
    print('out.txt excluding Time used', digest)
    if 'flags.bin' in rec:
        g = ctl['ndata']
        s = int((a/'main.trees').read_text().split()[0])
        extra = int(len(ctl['rgene_gamma'].split())>3 and ctl['rgene_gamma'].split()[3]=='1')
        n = s-1+2*(g+extra)+2*g*(s-1)
        for name, stride in [('flags.bin', n+1), ('state.bin', 8*(n+1))]:
            i = 0
            with (a/name).open('rb') as f, (b/name).open('rb') as h:
                while buf := f.read(1024*1024):
                    alt = h.read(len(buf))
                    if len(buf) != len(alt):
                        raise ValueError('short '+name)
                    if buf != alt:
                        pos = i+next(j for j,(x,y) in enumerate(zip(buf,alt)) if x != y)
                        raise ValueError((name, 'round (1-based)', pos//stride+1, 'byte',pos%stride))
                    if name=='flags.bin':
                        assert buf.count(0)+buf.count(1)==len(buf)
                    i += len(buf)
                assert i == rounds*stride and not h.read(1)
            print(name, i, rec[name])
        def scores(p):
            data = (p/'lnL.bin').read_bytes()
            return struct.unpack(f'={rounds}d', data)
        x,y = scores(a),scores(b)
        assert all(math.isfinite(v) for v in x+y)
        err = [abs(xx-yy) for xx,yy in zip(x,y)]
        print('lnL',sum(v!=0 for v in err),'different, first',
              next((i+1 for i,v in enumerate(err) if v),None),
              'max abs',max(err),'max scaled',max(d/(1+abs(v)) for d,v in zip(err,x)))
        assert max(err) < .001


if __name__ == '__main__':
    action, a, b = sys.argv[1:]
    {'instrument':instrument, 'compare':compare}[action](Path(a),Path(b))
