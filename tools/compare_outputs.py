# SPDX-License-Identifier: MIT
"""Compare a regenerated output file with the shipped copy in results/.

Policy (also stated in README.md, ENVIRONMENT.txt, REPLAY_RECEIPT.md and the CI workflow):
1. Byte-for-byte equality passes outright (this is what the macOS release replay gave for every compared file).
2. Otherwise both files are split into tokens (runs of characters other than white space and the separators
   = , : ( ) [ ] { }). The token sequences must have the same length. Every token that is not a decimal
   floating-point number (integers, exact rationals such as 307/11440000 or -21/50, symbolic expressions, labels,
   JSON keys and verdict lines such as "ALL CHECKS PASSED") must be identical.
3. A floating-point token (digits with a decimal point and/or an exponent) may differ only by
   - one unit in its last printed decimal place (a rounding flip of a printed float64 value), or
   - a relative 1e-9, absolute 1e-12 near zero (so that round-off quantities such as a zero singular value printed
     as 5.6e-18, or quadrature residuals of order 1e-16, may differ), or, for the quadrature output first4_three.json
     only, a relative 1e-8 (absolute 1e-12). The paper quotes the quadrature constants to at most eight significant
     digits (B_w = 0.659255, B = 0.04881142, ...), and its stated quadrature convergence is below 1e-11.
No output prints interpreter, environment or timing fields, so none are excluded (results/interpreter.txt records the
interpreter of the archived run and is not compared). Usage: compare_outputs.py SHIPPED NEW. Exit 0 when the files
agree, 1 otherwise. No assert (same behaviour under python -O).
"""
import os
import re
import sys

NUM = re.compile(r'^[+-]?((\d+\.\d*|\.\d+)([eE][+-]?\d+)?|\d+[eE][+-]?\d+)$')
LOOSER = {'first4_three.json': (1e-8, 1e-12)}


def tokens(text):
    return [t for t in re.split(r'[\s=,:()\[\]{}]+', text) if t]


def is_float(tok):
    return bool(NUM.match(tok))


def last_place(tok):
    t = tok.lstrip('+-')
    mant, _, exp = t.replace('E', 'e').partition('e')
    decimals = len(mant.split('.')[1]) if '.' in mant else 0
    return 10.0 ** ((int(exp) if exp else 0) - decimals)


def close(x, y, rel, ab):
    if not (is_float(x) and is_float(y)):
        return False
    fx, fy = float(x), float(y)
    d = abs(fx - fy)
    if d <= 1.000001 * max(last_place(x), last_place(y)):
        return True
    return d <= max(ab, rel * max(abs(fx), abs(fy)))


def main(argv):
    old_b, new_b = open(argv[1], 'rb').read(), open(argv[2], 'rb').read()
    if old_b == new_b:
        print(f'outputs match byte for byte: {argv[2]} equals {argv[1]}')
        return 0
    rel, ab = LOOSER.get(os.path.basename(argv[1]), (1e-9, 1e-12))
    a, b = tokens(old_b.decode('utf-8')), tokens(new_b.decode('utf-8'))
    if len(a) != len(b):
        print(f'COMPARISON FAILED: token counts differ ({len(a)} vs {len(b)})')
        return 1
    floats = 0
    for i, (x, y) in enumerate(zip(a, b)):
        if x == y:
            continue
        if close(x, y, rel, ab):
            floats += 1
            print(f'  float token {i}: {x} vs {y} (within the declared tolerance)')
            continue
        print(f'COMPARISON FAILED at token {i}: {x!r} vs {y!r}')
        return 1
    print(f'outputs match within the declared tolerance: {floats} floating-point tokens differ; all other tokens identical')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
