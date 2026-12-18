#!/usr/bin/env python3
"""Ball enclosure of the full Euler-product integral for C_1 (python-flint 0.9.0).
See the paper for the analytic majorant and both infinite tails.
"""
from math import factorial, isqrt
from flint import arb, acb, ctx
from verify_endpoint import require


def primes(N):
    a = [True]*(N+1)
    for p in range(2,isqrt(N)+1):
        if a[p]:
            for j in range(p*p,N+1,p):
                a[j] = False
    return (j for j in range(2,N+1) if a[j])


def main():
    ctx.prec = 128
    P = 16384
    T = 40
    h = arb(1)/40
    pi = arb.pi()
    K = 55*192**2
    M = 2*K*pi.exp()*factorial(18)/pi**19
    quad = 2*M/((pi/2/h).exp()-1)
    tail = 2*K*(1+T)**18*(-pi*T).exp()/(pi-18/arb(T+1))
    pr = [(arb(p).log(), 2/((p+1)*arb(p)**arb('0.75'))) for p in primes(P)]
    print('prime cutoff', P, 'prime count', len(pr))
    print('mesh',h, 'last node',T)
    print('strip discretization error <=',quad.str(12))
    print('node tail <=',tail.str(12))
    total = arb(0)
    for n in range(40*T+1):
        x = h*n
        z = acb(arb(1)/4, x)
        phi = (1+z).gamma()*(z-2)**3*(z-1).zeta()**3
        prod = arb(1)
        for logp, a in pr:
            prod *= 1-a*(x*logp).cos()
        total += (2 if n else 1)*abs(phi)**2 * prod
    const = arb('2.5').zeta()/(4*pi*arb(2).zeta())
    cp = const * (h*total + arb(0,(quad+tail).upper()))
    require(arb('0.01027647336') < cp < arb('0.01027647337'), 'truncated integral')
    print('constant with truncated Euler product',cp.str(18))
    delta = 8/(3*arb(P)**arb('0.75'))
    low, high = cp*(1-delta), cp*delta.exp()
    require(low > arb('0.01025') and high < arb('0.01030'), 'C1 interval')
    print('C1 lower endpoint bound',low.str(16))
    print('C1 upper endpoint bound',high.str(16))
    require(arb('0.17403')**2 > arb('1.714')**2*arb('0.01030'),'relative bound')
    print('C1 in (0.01025,0.01030). The relative one-sided limsup exceeds 1.714.')


if __name__ == '__main__':
    main()
