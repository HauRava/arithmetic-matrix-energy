#!/usr/bin/env python3
"""Compute squared ratio norms by the Möbius grouping. Requires python-flint 0.9.0."""
from math import isqrt
from flint import arb, ctx
from verify_endpoint import require


def precompute(M):
    # tau_3 is multiplicative with prime power (e+1)(e+2)/2.
    mu = [1]*(isqrt(M)+1)
    d3 = [1]*(M+1)
    for p in range(2,M+1):
        if d3[p]!=1:
            continue
        if p<len(mu):
            for j in range(p,len(mu),p):
                mu[j] *= -1
            for j in range(p*p,len(mu),p*p):
                mu[j] = 0
        e, pe = 1, p
        while pe<=M:
            for j in range(pe,M+1,pe):
                d3[j] = (d3[j]*(e+2))//e
            pe *= p
            e += 1
    return mu, d3


def grouped_at(N, mu, d3):
    M = N*128
    x = (-arb(1)/N).exp()
    # B_k for k=1, with w=vq. The inner loop is Horner multiplication
    # with coefficients j^2 tau_3(j) W(jw/N) N^3. No assumed cancellations.
    B = [arb(0)]*(M+1)
    t = arb(1)
    n3=N**3
    for w in range(1,M+1):
        t *= x
        acc=arb(0)
        for j in range(M//w,0,-1):
            h=j*w
            acc=(acc+((h-12*N)*h*h+37*h*N*N-27*n3)*d3[j]*j*j)*t
        B[w] = acc/n3
    vec = list(B)
    for q in range(2,isqrt(M)+1):
        if mu[q]:
            for v in range(q,M//q+1,q):
                vec[v] += B[v*q]*(mu[q]*q*q)
    # Error in both vector norms is at most the absolute scalar tail majorant.
    ratio = x*(arb(M+2)/(M+1))**6
    require(0 < ratio < 1, 'tail ratio')
    tail = 308*(M+1)**6*x**(M+1)/(1-ratio)
    error = arb(0,tail.upper())
    root = arb(N).sqrt()
    L1 = (sum(abs(y) for y in vec)+error)/(N*root)
    norm = (sum(y*y for y in vec).sqrt()+error)/(N*root.sqrt())
    result = (sum(vec)+error)/(N*root.sqrt())
    require(norm.rad()<arb('1e-13') and result.rad()<arb('1e-13'),'precision')
    return L1,norm**2,result


def main():
    ctx.prec = 192
    samples=[16,64,256,1024,4096]
    mu, d3=precompute(128*max(samples))
    print('N | sum |A_v| / N^(3/2) | D^2 / N^(5/2) | A / N^(5/4)')
    for N in samples:
        print(N,*(z.str(16) for z in grouped_at(N,mu,d3)),sep=' | ',flush=True)


if __name__=='__main__':
    main()
