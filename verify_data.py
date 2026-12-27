"""Verify public file identities and branch indexing for this Figshare deposit.
Only handles the literal sequential alignments and Newick dialect used here.
GPL-3.0-only. dIHlHIb, 2026.
"""
from pathlib import Path
from hashlib import sha256
import sys
import re

files = {
    'partitioned_alignment.phy': (31150867, '0d06dab771f38dc17b4cee1730476ec8f6f4132b189c2458b019e45b07304485'),
    'unpartitioned_alignment.phy': (31150870, '4d877852109ffa4c56ceba146333a934684d1e4bb90477473a8228ee24775d1d'),
    'unpartitioned.in.BV': (31150873, '877b8ad38d472826bf605b2c95c20b7ba69161bf03dc1cc5d850e6b4287ddcff'),
    'partitioned.in.BV': (31150876, '3484ad88b5cfdfd3ece73e1340203ed7541f64026407acebe99eedcc76df7a86'),
    'standard_calibration_input.txt': (31150879, '2ed2f3eeb3839aba4d234186a4b2069b516b3008c194c9d6f6a5fa9554946402'),
}


def parse(newick):
    tokens = re.findall(r'[(),:]|[\w.\-]+', re.sub("'[^']*'", '', newick))
    def node():
        x = tokens.pop(0)
        kids = []
        if x == '(':
            while True:
                kids.append(node())
                delim = tokens.pop(0)
                if delim == ')':
                    break
                assert delim == ','
        b = None
        if tokens and tokens[0] == ':':
            tokens.pop(0)
            b = float(tokens.pop(0))
        return x, kids, b
    result = node()
    assert not tokens
    return result


def leaves(node):
    x, kids, b = node
    if not kids:
        return {x}
    return set.union(*(leaves(k) for k in kids))


def preorder(children):
    for child in children:
        yield child
        yield from preorder(child[1])


def verify(folder):
    for name, (_, h) in files.items():
        if sha256((folder/name).read_bytes()).hexdigest() != h:
            raise ValueError('Unexpected bytes in '+name)
    t = parse((folder/'standard_calibration_input.txt').read_text().split('\n',1)[1].split(';')[0])
    left, right = t[1]
    assert len(left[1]) == 2
    # Remove the root as in PAML, attach the right subtree last.
    expected = [leaves(e) for e in preorder(left[1]+[right])]
    assert len(leaves(t)) == 177 and len(expected) == 351
    for key, count in [('unpartitioned',1), ('partitioned',4)]:
        seq = iter((folder/(key+'_alignment.phy')).read_text().split())
        bv = iter(line.strip() for line in (folder/(key+'.in.BV')).read_text().splitlines() if line.strip())
        for i in range(count):
            assert next(seq) == '177'
            length = int(next(seq))
            names = set()
            for _ in range(177):
                names.add(next(seq))
                assert len(next(seq)) == length
            assert names == leaves(t)
            assert next(bv) == '177'
            actual = list(preorder(parse(next(bv).split(';')[0])[1]))
            assert [leaves(e) for e in actual] == expected
            mle = list(map(float,next(bv).split()))
            assert [e[2] for e in actual] == mle
            assert len(next(bv).split()) == 351 and 'Hessian' in next(bv)
            for _ in range(351):
                assert len(next(bv).split()) == 351
            print(key, i+1, length, 'sites, 351 ordered branches OK')
        assert next(seq,None) is None and next(bv,None) is None


if __name__ == '__main__':
    verify(Path(sys.argv[1]))
