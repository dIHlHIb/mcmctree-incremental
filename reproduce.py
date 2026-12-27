#!/usr/bin/env python3
"""Build, test and benchmark the patch in fresh directories. dIHlHIb, 2026. GPL-3.0-only."""
import argparse
import os
import platform
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request

from audit import compare, instrument
from bench import inputs, run, sha
from verify_data import files, verify

HERE = Path(__file__).resolve().parent
PIN = {
    'src/mcmctree.c':'e2222164dc94881e57d6b7cfee947f5937711135f90207a6b207b085713f1833',
    'src/tools.c':'ef636b4e3f90474b2204530c34e5d80e37521bd87bc9b8bc506b362385d90c74',
    'src/paml.h':'210c73a1f487ab9802a5f97753c75906fa40f5bac0327b73c5623ab6c999c214',
    'src/treesub.c':'fb7278152bf7d045d1bcf5e73bb6176fb78a9430b6a669a4919fafaea9629007',
    'examples/DatingSoftBound/mtCDNApri123.txt':'bd96fb793861bbbe29df898d2876a0692bbfbc193a78979d65088316519ce3f4',
    'examples/DatingSoftBound/mtCDNApri.trees':'87073cec6ca7ac0b054d6828c2f9252926a78a8b98022fec3a4f72c3b122a220',
}
# Apple Silicon benchmark settings. x86 clang rejects -mcpu=native.
NATIVE = '-mcpu=native' if platform.machine().lower() in ('arm64','aarch64') else '-march=native'
OPTIONS = {
    'opt':f'-O3 {NATIVE} -ffp-contract=off',
    'sum':f'-O3 {NATIVE} -ffp-contract=off -fno-signed-zeros -fno-trapping-math -fassociative-math',
    'std':'-O3',
    'san':'-O1 -g -ffp-contract=off -fno-omit-frame-pointer -fsanitize=address,undefined',
    'hist':'-O3 -ffp-contract=off',
    'vec':f'-O3 {NATIVE} -ffast-math',
}


def build(paml, dest, mode):
    for name, digest in PIN.items():
        if sha(paml/name) != digest:
            sys.exit('Unexpected upstream file '+name)
    src = paml/'src'
    dest.mkdir(parents=True)
    mod = dest/'patched'
    (mod/'src').mkdir(parents=True)
    shutil.copyfile(src/'mcmctree.c',mod/'src/mcmctree.c')
    with (HERE/'incremental.patch').open('rb') as patch:
        subprocess.run(['patch','-p1'], cwd=mod, stdin=patch, check=True)
    instrument(src/'mcmctree.c', dest/'ref.c')
    instrument(mod/'src/mcmctree.c', dest/'audit.c')
    cc = [os.environ.get('CC','clang'), *OPTIONS[mode].split(),
          '-Wall','-Wno-unused-variable','-Wno-unused-result']
    subprocess.run([cc[0],'--version'],check=True)
    print(*cc,flush=True)
    obj = dest/'tools.o'
    subprocess.run(cc+['-c',src/'tools.c','-o',obj],check=True)
    targets = {'stock':src/'mcmctree.c', 'fast':mod/'src/mcmctree.c',
               'ref':dest/'ref.c', 'audit':dest/'audit.c', 'baseml':src/'baseml.c',
               'unit':HERE/'test_cache.c'}
    if mode == 'vec':
        # The finite-value guards in the cache require finite-math-only off.
        targets = {'stock':src/'mcmctree.c'}
    for name, path in targets.items():
        extra = ['-I',mod/'src'] if name=='unit' else []
        subprocess.run(cc+extra+['-I',src,path,obj,'-o',dest/name,'-lm'],check=True)


def download(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for name,(file_id,digest) in files.items():
        path = folder/name
        if not path.exists():
            url = f'https://ndownloader.figshare.com/files/{file_id}'
            with urllib.request.urlopen(url,timeout=120) as f, path.open('xb') as out:
                shutil.copyfileobj(f,out)
        if sha(path) != digest:
            sys.exit('Unexpected data in '+name)
    verify(folder)


def main():
    if not __debug__:
        sys.exit('Assertions must be enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['build','fetch','test','prep','time','audit','single'])
    p.add_argument('--paml',type=Path,default=Path('paml'))
    p.add_argument('--bin',type=Path,default=Path('bin'))
    p.add_argument('--data',type=Path,default=Path('data'))
    p.add_argument('--out',type=Path,default=Path('results'))
    p.add_argument('--mode',choices=OPTIONS,default='hist')
    p.add_argument('--case',choices=['small','one','four'],default='small')
    p.add_argument('--encoding',choices=['raw','patterns','tags','historical'],default='raw')
    p.add_argument('--bv',type=Path,default=HERE/'fixtures/primates.BV')
    p.add_argument('--reverse',action='store_true')
    p.add_argument('--stock',action='store_true',help='Use stock for single')
    for key in ('clock','seed','burnin','nsample','sampfreq','cleandata'):
        p.add_argument('--'+key,type=int)
    args = p.parse_args()
    base = args.bin.resolve()
    if args.action=='build':
        return build(args.paml.resolve(),base,args.mode)
    if args.action=='fetch':
        return download(args.data)
    if args.case!='small':
        verify(args.data)
    out = args.out.resolve()
    out.mkdir(parents=True)
    ex = args.paml/'examples/DatingSoftBound'
    def one(label, exe, case, active, request=None, prepare=None, **opts):
        work = out/label
        ctl = inputs(work,case,args.data,ex,args.bv,encoding=args.encoding,**opts)
        if prepare:
            prepare(work)
        return run(work,base/exe,ctl,active,base/'baseml',request=request)

    if args.action == 'test':
        assert args.case=='small' and args.encoding=='raw'
        from regression import tests
        tests(base, out, one)
        print('PASS')
        return
    if args.action == 'prep':
        one('prep','stock','small',False,usedata=3)
        return
    kw = {key:vars(args)[key] for key in ('clock','seed','burnin','sampfreq','nsample','cleandata')
          if vars(args)[key] is not None}
    if args.action=='single':
        one('single','stock' if args.stock else 'fast',args.case,not args.stock,**kw)
        return
    a,b = ('stock','fast') if args.action == 'time' else ('ref','audit')
    sides = [('a',a,False),('b',b,True)]
    rec = {}
    for label,exe,active in (sides[::-1] if args.reverse else sides):
        rec[label] = one(label,exe,args.case,active,**kw)
    compare(out/'a',out/'b')
    if args.action == 'time':
        for metric in ('wall','cpu'):
            print(metric, '%.3fx'%(rec['a'][metric]/rec['b'][metric]))


if __name__ == '__main__':
    main()
