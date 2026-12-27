#!/usr/bin/env python3
"""Compare ASan/UBSan screens from the release tests. GPL-3.0-only, dIHlHIb, 2026."""
from pathlib import Path
import argparse
import re


def findings(path):
    text = (path/'screen').read_text(errors='replace')
    if 'AddressSanitizer' in text or 'DEADLYSIGNAL' in text:
        raise RuntimeError(f'ASan or fatal signal in {path}')
    locations = set()
    for line in text.splitlines():
        if 'runtime error:' in line:
            m = re.search(r'([\w.]+:\d+:\d+): runtime error: (.+)', line)
            if not m:
                raise RuntimeError(line)
            # Ignore random seed operands, retain source position and error type.
            locations.add((m[1], m[2].split(':')[0]))
    return locations


def check(stock, patched):
    a, b = findings(stock), findings(patched)
    print(patched.name, 'stock', sorted(a), 'patch', sorted(b))
    if b - a:
        raise RuntimeError(f'Inspect unmatched diagnostics in {patched}: {b-a}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('suite', type=Path, help='Output directory from test')
    p.add_argument('preparation', type=Path, help='Output directory from stock prep')
    p.add_argument('pairs', type=Path, nargs='*', help='Additional paired runs')
    args = p.parse_args()
    controls = sorted(args.suite.glob('*-a'))
    if len(controls) != 20:
        raise RuntimeError('Incomplete test output')
    for stock in controls:
        check(stock, stock.with_name(stock.name[:-1]+'b'))
    check(args.preparation/'prep', args.suite/'matrix')
    for pair in args.pairs:
        check(pair/'a', pair/'b')
    print('No unmatched patch diagnostics')
