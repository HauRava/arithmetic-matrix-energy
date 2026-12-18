#!/usr/bin/env python3
"""Reproduce the finite lower bound for both signs (python-flint 0.9.0).

This is a finite ball-arithmetic calculation. No assertion about all zeros
is needed. The grid consists of 80 * 32 * 8 points. We work on differences
only. One of each pair of opposite differences suffices by conjugation.
"""
from itertools import product
from flint import acb, acb_series, arb, ctx
from importlib.metadata import version


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def coeff(r):
    """Return c at a certified simple zero r on the line."""
    require(r.real == arb(1)/2, 'real part')
    z = r/2
    deriv = acb_series([r, 1]).zeta()[1]
    require(0 not in deriv, 'zeta derivative')
    return (1+z).gamma() * (z-2)**3 * (z-1).zeta()**3 * (z+1).zeta() / (2*deriv)


def main():
    ctx.prec = 160
    ctx.cap = 2
    print('python-flint', version('python-flint'), 'working bits', ctx.prec)
    sizes = (80, 32, 8)
    zeros = [acb.zeta_zero(j) for j in (1, 2, 3)]
    height = [r.imag for r in zeros]
    require(0 < height[0] < height[1] < height[2], 'ordered positive ordinates')
    amps = [2*abs(coeff(r)) for r in zeros]
    for x, a in zip(height, amps):
        print('gamma', x.str(25), 'amplitude', a.str(25))
    print('Second/first', (amps[1]/amps[0]).str(22))
    bound = sum(a*(arb.pi()/(n+1)).cos() for a,n in zip(amps, sizes))
    require(arb('0.17403546068') < bound < arb('0.17403546069'), 'constant')
    # Each tested height equals twice a frequency difference. Neither its
    # value nor its zeta image may contain zero, except at unit vectors.
    count = 0
    minval = arb(1)
    for v in product(*(range(1-n, n) for n in sizes)):
        if v <= (0,0,0) or sum(map(abs, v)) == 1:
            continue
        y = sum(t*m for t, m in zip(height, v))
        require(0 not in y, ('grid collision', v))
        val = acb(arb(1)/2, y).zeta()
        require(0 not in val, ('possible extra edge', v, val))
        if abs(val).lower() < minval:
            minval = abs(val).lower()
        count += 1
    require(count == (159*63*15-1)//2 - 3, 'case count')
    require(minval > arb('0.000002'), 'minimum zeta magnitude')
    print('Nonunit differences (up to sign)', count)
    print('All differences distinct from 0 and all extra zeta values exclude 0.')
    print('Lower bound for tested zeta magnitudes:', minval.str(12))
    print('Grid constant:', bound.str(26))
    print('Certified comparison: grid constant > 0.17403.')


if __name__ == '__main__':
    main()
