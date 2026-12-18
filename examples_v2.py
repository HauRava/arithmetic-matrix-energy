#!/usr/bin/env python3
"""Direct sums, independent of the spectral approximation. python-flint 0.9.0."""
from flint import arb, acb, ctx
from verify_endpoint import coeff, require


def energies(M):
    # Local squared GCD-column entries. There are (e+1)(e+2)/2 terms
    # equal to p^(2e). Upper diagonal distance j gives e+1-j copies.
    val = [1]*(M+1)
    for p in range(2, M+1):
        if val[p] != 1:
            continue
        pe, prev, e = p, 1, 1
        while pe <= M:
            loc = pe**2*((e+1)*(e+2)//2)
            loc += sum((e+1-j)*p**(2*(e-j)) for j in range(1,e+1))
            for n in range(pe, M+1, pe):
                require(val[n] % prev == 0, ('local factor', n, p))
                val[n] = val[n]//prev*loc
            pe, prev, e = pe*p, loc, e+1
    return val


def direct(N, val):
    M = 128*N
    base = (-arb(1)/N).exp()
    # Horner summation with exact integer coefficients.
    s = arb(0)
    for n in range(M, 0, -1):
        s = (s + val[n]*(n**3-12*n*n*N+37*n*N*N-27*N**3))*base
    s = s / N**3
    ratio = base*(arb(M+2)/(M+1))**6
    require(ratio < 1, 'tail ratio')
    tail = 308*(M+1)**6 * base**(M+1)/(1-ratio)
    s += arb(0, tail.upper())
    return s / (N*arb(N).sqrt().sqrt())


def main():
    ctx.prec, ctx.cap = 192, 2
    samples = [16,64,256,1024,4096,16384]
    val = energies(128*max(samples))
    zeros = [acb.zeta_zero(j) for j in (1,2,3)]
    harmonics = [(r.imag/2, coeff(r)) for r in zeros]
    print('N | A(N)/N^(5/4) | one pair + origin | three pairs + origin | signed residual')
    for N in samples:
        d = direct(N,val)
        t = arb(N).log()
        parts = [2*(c*acb(0,x*t).exp()).real for x,c in harmonics]
        corr = -1/(108*arb(N).sqrt().sqrt())
        s = sum(parts)+corr
        require(d.rad() < arb('1e-14'), ('wide interval',N,d))
        print(N, *(x.str(14) for x in (d,parts[0]+corr,s,d-s)), sep=' | ')


if __name__ == '__main__':
    main()
