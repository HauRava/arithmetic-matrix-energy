#!/usr/bin/env python3
"""Exact checks for Hau Rava, Arithmetic Matrix Energy and the Riemann Hypothesis.
Python 3.10+ standard library only. No zero ordinates or floating-point data.
All sums, inequalities, and reported rounding decisions use integer arithmetic.
"""
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, gcd, isqrt, prod

NMAX, KMAX = 200, 4
SAMPLES = (2, 4, 8, 16)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


@lru_cache(None)
def divs(n):
    r = [d for d in range(1, isqrt(n)+1) if n % d == 0]
    return tuple(r + [n//d for d in r[::-1] if n//d != d])


@lru_cache(None)
def factors(n):
    out = []
    p = 2
    while p*p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e:
            out.append((p, e))
        p += 1
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def mu(n):
    return prod(-1 if e == 1 else 0 for _, e in factors(n))


def jordan(n, k):
    return prod(p**(k*(e-1)) * (p**k-1) for p, e in factors(n))


@lru_cache(None)
def sigma(n, u):
    return sum(d**u for d in divs(n))


@lru_cache(None)
def energy(n, k, h):
    # Square the entries algebraically, so no square roots are computed.
    return sum(gcd(d, b)**(2*k) * (n//d)**(k-h) * (n//b)**(k+h)
               for d in divs(n) for b in divs(n))


def via_jordan(n, k, h):
    return sum(jordan(r, 2*k)*sigma(n//r, k-h)*sigma(n//r, k+h)
               for r in divs(n))


@lru_cache(None)
def b_scaled(n, k, h):
    # n^k B_{k,h}(n), from two independent divisor convolutions.
    return sum(d**(2*k)*len(divs(d)) *
               sum(t**(k-h)*(n//d//t)**(k+h) for t in divs(n//d))
               for d in divs(n))


def via_squares(n, k, h):
    return sum(mu(q)*q**(2*k)*b_scaled(n//(q*q), k, h)
               for q in range(1, isqrt(n)+1) if n % (q*q) == 0)


def euler_coefficient(p, e, k, h):
    # Coefficient of x^e in the uncentered Euler factor.
    coeff = [1] + [0]*e
    for j in (2*k, 2*k, k-h, k+h):
        for i in range(1, e+1):
            coeff[i] += p**j * coeff[i-1]
    return coeff[e] - (p**(2*k)*coeff[e-2] if e >= 2 else 0)


def verify_coefficients():
    cases = endpoints = spectral = column = 0
    for k in range(1, KMAX+1):
        for n in range(1, NMAX+1):
            for h in range(k+1):
                direct = energy(n, k, h)
                euler = prod(euler_coefficient(p, e, k, h) for p, e in factors(n))
                require(direct == via_jordan(n, k, h) == via_squares(n, k, h) == euler,
                        ('coefficient', n, k, h))
                cases += 1
                endpoints += int(k == h)
            rhs = sum(2**len(factors(u))*(n//u)**k*len(divs(n//u)) for u in divs(n))
            require(energy(n, k, 0) == n**k * rhs, ('spectrum', n, k))
            spectral += 1
            # Check U times the claimed column, clearing the denominator n^k.
            for d in divs(n):
                value = sum(mu(b) * (gcd(d, b)*(n//b))**k for b in divs(n))
                require(value == (jordan(n, k) if d == 1 else 0), ('column', n, k, d))
                column += 1
    print(f'{cases} parameter triples agree across four energy computations.')
    print(f'{endpoints} of these triples are at h=k. They are included in the total.')
    print(f'{spectral} symmetric trace identities and {column} inverse-column rows passed.')
    print('E_1(n) for n = 1, 2, 3, 4, 6, 12 ->',
          [energy(n, 1, 1) for n in (1, 2, 3, 4, 6, 12)])


def verify_real_parameter():
    # Group both sides of the Jordan identity by the rational base of the power t^h.
    # Equality of the coefficient dictionaries certifies all real h here.
    count = 0
    for k in range(1, KMAX+1):
        for n in range(1, NMAX+1):
            lhs, rhs = defaultdict(int), defaultdict(int)
            for d in divs(n):
                for b in divs(n):
                    lhs[Q(d, b)] += ((n//d)*(n//b)*gcd(d, b)**2)**k
            for r in divs(n):
                J = jordan(r, 2*k)
                for u in divs(n//r):
                    for v in divs(n//r):
                        rhs[Q(v, u)] += J * (u*v)**k
            require(lhs == rhs, ('formal parameter', n, k))
            count += 1
    print(f'{count} coefficient dictionaries agree for the real parameter h.')


def verify_weights():
    for k in range(1, 33):
        b = 2*k+1
        coeff = [-b**3, 3*b*b+3*b+1, -3*(b+1), 1]
        # Four exact evaluations certify a degree <= 3 polynomial identity.
        for z in (-3, 0, 2, 7):
            val = sum(c*prod(k+z+i for i in range(j)) for j, c in enumerate(coeff))
            require(val == (z-k-1)**3, ('cubic', k, z))
        if k == 1:
            require(coeff == [-27, 37, -12, 1], 'specific kernel')
    # The cubic rational approximant agrees with exp(-t) through degree six.
    for j in range(7):
        lhs = sum(c*Q((-1)**(j-i), factorial(j-i))
                  for i, c in enumerate((120, 60, 12, 1)) if i <= j)
        require(lhs == (120, -60, 12, -1, 0, 0, 0)[j], ('Taylor', j))
    print('32 cubic Mellin polynomials and the rational exponential expansion passed.')


def cubic_scaled(n, N):
    return n**3 - 12*n*n*N + 37*n*N*N - 27*N**3


def power_sum(coeff, rat):
    """Exact sum c_j rat^j by integer Horner evaluation, coefficients from j=1."""
    p, q = rat.numerator, rat.denominator
    value, scale = 0, 1
    for c in reversed(coeff):
        value = p*(c*scale+value)
        scale *= q
    return Q(value, scale)


def rounded(q, places):
    # Round to nearest, ties toward positive infinity. The displayed cases are strict.
    return (q*10**places + Q(1, 2)).__floor__()


def render(q, places=10):
    with localcontext() as ctx:
        ctx.prec = 40
        return format(Decimal(rounded(q, places)).scaleb(-places), f'.{places}f')


def integer_pair(N):
    """Return the integers I_N and B_N of the integer criterion. N must be >= 2."""
    if not isinstance(N, int) or N < 2:
        raise ValueError("N must be an integer at least 2")
    L = 32*N*(N-1).bit_length()
    p = 120*N**3-60*N**2+12*N-1
    q = 120*N**3+60*N**2+12*N+1
    # Forward recurrence for the scaled partial sum, using local Euler factors.
    acc, power = 0, 1
    for n in range(1, L+1):
        power *= p
        E = prod(euler_coefficient(v, e, 1, 1) for v, e in factors(n))
        acc = q*acc + power*E*cubic_scaled(n, N)
    return acc, N**3 * q**L


def check_integer_inequality(N, j, sign):
    """Evaluate the integer inequality at one triple. A finite test cannot certify the asymptotic claim."""
    if not isinstance(j, int) or j < 1 or sign not in (-1, 1):
        raise ValueError("use integer j >= 1 and sign +1 or -1")
    I, B = integer_pair(N)
    return max(0, sign*I)**(4*j) <= B**(4*j) * N**(5*j+4)


def sparse_index(m):
    """Compute the sample N_m in the sampling criterion by integer operations."""
    if not isinstance(m, int) or m < 1:
        raise ValueError("use integer m >= 1")
    num, den, power = 1, 1, 1
    for j in range(1, 4*m+1):
        step = (2*j-1)*(2*j)
        power *= m
        num = num*step + power
        den *= step
    return (2*num)//den


def verify_sparse():
    for m in range(1, 65):
        # Independent rational evaluation and a bound for the 2*cosh tail.
        exact = 2 * sum(Q(m**j, factorial(2*j)) for j in range(4*m+1))
        require(sparse_index(m) == exact.__floor__(), ('index', m))
        require(2*m < (8*m+3)*(8*m+4), ('tail ratio', m))
        require(4*m**(4*m+1) < factorial(8*m+2), ('tail', m))
    print('64 integer sample indices agree with exact rational sums.')
    print('The first eight sparse indices are', [sparse_index(m) for m in range(1, 9)])


def certified_sample(N):
    L, M = 32*N*(N-1).bit_length(), 128*N
    require(L <= M, 'sample cutoff exceeds verification cutoff')
    c = [energy(n, 1, 1)*cubic_scaled(n, N) for n in range(1, M+1)]
    R = Q(120*N**3-60*N**2+12*N-1, 120*N**3+60*N**2+12*N+1)
    exact = power_sum(c[:L], R) / N**3
    I, B = integer_pair(N)
    require(B > 0 and Q(I, B) == exact, ('integer pair', N))
    # Alternating Taylor bounds on y = exp(-1/N).
    low = sum(Q((-1)**j, N**j * factorial(j)) for j in range(20))
    high = low + Q(1, N**20 * factorial(20))
    require(0 < low < high < 1, 'Taylor order')
    pos, neg = [max(0, v) for v in c], [min(0, v) for v in c]
    # |E_1(n) W(n/N)| <= 308 n^6, ratio bounded beyond M.
    ratio = high * Q(M+2, M+1)**6
    require(ratio < 1, 'tail ratio')
    tail = 308*(M+1)**6*high**(M+1)/(1-ratio)
    lower = (power_sum(pos, low) + power_sum(neg, high))/N**3 - tail
    upper = (power_sum(pos, high) + power_sum(neg, low))/N**3 + tail
    require(0 <= upper-lower < Q(1, 10**15), ('interval', N))
    require(rounded(lower, 10) == rounded(upper, 10), ('rounding', N))
    print(f'{N:3d} {L:5d} {render(lower):>20s} {render(exact):>20s}')



def verify_ratios_and_splits():
    """Cross-check the grouping and both competing decompositions."""
    groups = identities = 0
    for n in range(1, NMAX+1):
        for k in range(1,KMAX+1):
            by_v = defaultdict(int)
            for d in divs(n):
                for b in divs(n):
                    v = b//gcd(d,b)
                    by_v[v] += (n//v)**(2*k)
            for v in divs(n):
                total = 0
                for q in divs(v):
                    if n % (v*q) == 0:
                        j = n//(v*q)
                        tau3 = sum(len(divs(g)) for g in divs(j))
                        total += mu(q)*(q*j)**(2*k)*tau3
                require(by_v[v] == total, ('ratio',n,k,v))
                groups += 1
            require(sum(by_v.values()) == energy(n,k,k), ('total',n,k))
            # Weighted excess on the unordered off-diagonal pairs.
            excess = sum(((n//b)*gcd(d,b))**(2*k)
                         + ((n//d)*gcd(d,b))**(2*k)
                         - 2*((n//b)*(n//d)*gcd(d,b)**2)**k
                         for d in divs(n) for b in divs(n) if d>b)
            require(excess == energy(n,k,k)-energy(n,k,0), ('excess',n,k))
            require((excess > 0) == (n>1), ('positive', n,k))
        cross = sum(gcd(d,b)*(n//b)**2 for d in divs(n) for b in divs(n))
        norm = sum((n//b)**2 for d in divs(n) for b in divs(n))
        res = sum(((gcd(d,b)-1)*(n//b))**2 for d in divs(n) for b in divs(n))
        require(res+2*cross-norm == energy(n,1,1), ('unit split', n))
        # Denominator 1/zeta(2z) contributes mu(q) q^2 in uncentered coefficients.
        x1 = x2 = 0
        for q in range(1, isqrt(n)+1):
            if n % (q*q):
                continue
            h = n//(q*q)
            for m in divs(h):
                pref = mu(q)*q**2*m**2*len(divs(m))
                x1 += pref * sigma(h//m,1)
                x2 += pref * len(divs(h//m))
        require((x1,x2)==(cross,norm),('split quotients',n))
        identities += 1
    print(f'{groups} individual reduced-denominator coefficients passed.')
    print(f'{identities*KMAX} paired excess and {identities} rank-one checks passed.')


def verify_covariances():
    # For a fixed pair r,s, count v divisible by both. Compare to the
    # squarefree density computation before asymptotics, with exact floor sums.
    cap, count = 2048, 0
    for r in range(1,41):
        for s in range(1,41):
            ell = r*s//gcd(r,s)
            a, b = ell//r, ell//s
            P, L = a*b, cap//ell
            direct = sum(mu(v//r)*mu(v//s) for v in range(ell,cap+1,ell))
            floor_sum = sum(mu(d)*sum(mu(j)*(L//(d*d*j)) for j in divs(P))
                            for d in range(1,isqrt(L)+1) if gcd(d,P)==1)
            require(direct == mu(a)*mu(b)*floor_sum, ('density',r,s))
            count += 1
    print(f'{count} exact covariance sums agree with squarefree inclusion-exclusion.')




def grouped_integers(N):
    """Returns (I_N, J_N, B_N) of the finite vector test, for small samples."""
    if type(N) is not int or N < 2:
        raise ValueError("use an integer N >= 2")
    L = 32*N*(N-1).bit_length()
    p = 120*N**3-60*N**2+12*N-1
    q = 120*N**3+60*N**2+12*N+1
    vals = [0]*(L+1)
    u = q**L
    B = N**3 * u
    for n in range(1,L+1):
        u = (u//q)*p
        weight = u*cubic_scaled(n,N)
        for v in divs(n):
            c = sum(1 for d in divs(n) for b in divs(n) if b//gcd(d,b)==v)
            vals[v] += c*(n//v)**2 * weight
    return sum(vals), sum(t*t for t in vals), B


def verify_vectors():
    print('Integer vector tests on N = 2, 4, 8, 16')
    for N in SAMPLES:
        I, J, B = grouped_integers(N)
        require((I,B)==integer_pair(N) and J>0, ('grouped vector',N))
        print('N =',N,'I^2/J =', render(Q(I*I, J)), 'J bits =', J.bit_length())



def main():
    verify_coefficients()
    verify_real_parameter()
    verify_weights()
    verify_sparse()
    verify_ratios_and_splits()
    verify_covariances()
    verify_vectors()
    print('  N     L                 A(N)             A_hat(N)')
    for N in SAMPLES:
        certified_sample(N)
    print('All four cleared integer pairs agree with independent rational evaluations.')
    print('A(N) enclosures have width below 10^-15. Both columns rounded to 10 places.')
    print('All finite checks passed. No zero-location or asymptotic estimate was assumed or tested.')


if __name__ == '__main__':
    main()
