#!/usr/bin/env python3
"""Compare the four LaTeX tables to the numerical transcripts, using exact decimals.

Run after the five calculations. This checks transcription and agreement
of the two routes to the arithmetic sum. Use a directory name as argument
to read newly generated transcripts instead of the bundled 'checks'.
"""
from pathlib import Path
from fractions import Fraction as Q
import re
import sys


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def ball(s):
    x, e = map(Q, s.strip(' []').split(' +/- '))
    return x-e, x+e


def rounded(s, interval):
    # Strict inclusion avoids depending on the tie-breaking convention.
    x = Q(s)
    half = Q(1, 2 * 10**len(s.split('.')[1]))
    lo, hi = interval
    require(x-half < lo <= hi < x+half, (s, interval))


def rows(tex):
    for body in re.findall(r'\\midrule(.*?)\\bottomrule', tex, re.S):
        yield [[x.replace('$','').strip() for x in row.split('&')]
               for row in body.strip().split(r'\\') if row.strip()]


def read_results(file):
    return {int(s[0]):list(map(ball, s[1:]))
            for s in (line.split(' | ') for line in file.read_text().splitlines()[1:])}


def check():
    root = Path(__file__).resolve().parent
    checks = Path(sys.argv[1]) if len(sys.argv)>1 else root/'checks'
    tex = (root/'Arithmetic_Matrix_Energy_V2.tex').read_text()
    grid, direct, norms, exact = rows(tex)
    ep = (checks/'endpoint.txt').read_text()
    zeros = re.findall(r'gamma (\[.*?\]) amplitude (\[.*?\])', ep)
    require(len(zeros)==len(grid)==3, 'zero count')
    for j, (row, pair, n) in enumerate(zip(grid, zeros, [80,32,8]), 1):
        require((int(row[0]), int(row[3])) == (j,n), 'vertex count')
        rounded(row[1],ball(pair[0]))
        rounded(row[2],ball(pair[1]))
    a = read_results(checks/'examples.txt')
    b = read_results(checks/'norms.txt')
    for tab, results, expected in ((direct,a,6), (norms,b,5)):
        require(len(tab)==len(results)==expected, 'sample count')
        require(set(map(lambda r:int(r[0]),tab))==set(results), 'sample indices')
        for index, *row in tab:
            vals = results[int(index)]
            require(len(vals)==len(row), 'columns')
            for s, bounds in zip(row, vals):
                rounded(s,bounds)
    require(set(b)<=set(a), 'matched samples')
    for n in b:
        x,y = a[n][0], b[n][-1]
        require(max(x[0],y[0])<=min(x[1],y[1]), ('disjoint intervals',n))
    log = (checks/'arithmetic.txt').read_text()
    for row in exact:
        require(row in [line.split() for line in log.splitlines()],row)
    require(len(exact)==4, 'rational table')
    ratios = re.findall(r'I\^2/J = ([0-9.]+)', log)
    quote = tex.split('$I_N^2/J_N$ equal to ')[1].split('respectively')[0]
    values = re.findall(r'\$(\d+\.\d+)\$',quote)
    require(len(ratios)==len(values)==4,'integer ratios')
    for s, t in zip(values,ratios):
        rounded(s,(Q(t)-Q(1,2*10**10),Q(t)+Q(1,2*10**10)))
    print('Four tables and four integer ratios agree with the recorded calculations.')
    print('All five pairs of arithmetic enclosures overlap.')


if __name__ == '__main__':
    check()

