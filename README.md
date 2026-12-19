# A One-Sided Bound Equivalent to the Riemann Hypothesis: Arithmetic Matrix Energy and Reduced Denominators

Hau Rava · Version 2 · 18 December 2026

This repository contains the six Python verification scripts and their recorded outputs in `checks/` for the [Version 2 preprint on Zenodo](https://doi.org/10.5281/zenodo.25395136). [Read the Version 2 PDF here](Arithmetic_Matrix_Energy_V2.pdf). The LaTeX source remains on Zenodo.

## Reading the paper

Theorem A on page 1 relates the signed sum to the Euclidean norm of the contributions grouped by reduced denominator. Section 4 proves the norm asymptotic. Sections 5–7 give the growth estimates and sampled tests. Theorem B on page 2 and its proof in Section 8 characterize the exact one-sided constant. Section 9 gives finite integer expressions with an eventual quantifier.

The calculations cover finite instances, numerical enclosures and transcription checks. The analytic proofs in the manuscript supply the limiting arguments. The calculations do not prove the Riemann hypothesis, simplicity of all zeros or a uniform bound for the full family of finite matrices.

## Reproducing the calculations

The tests were run with Python 3.12.16. The first calculation uses the standard library. The next four require python-flint 0.9.0, including its Arb and Acb support. The last script reads the resulting text files with exact rational arithmetic and compares them with the published tables. Before running the last script, download `Arithmetic_Matrix_Energy_V2.tex` from the linked Zenodo record and place it beside `verify_tables.py`.

```sh
python3 -m pip install python-flint==0.9.0
mkdir -p rerun
python3 verify_matrix_energy_v2.py > rerun/arithmetic.txt
python3 verify_endpoint.py > rerun/endpoint.txt
python3 verify_norm_constant.py > rerun/constant.txt
python3 examples_v2.py > rerun/examples.txt
python3 norm_examples.py > rerun/norms.txt
python3 verify_tables.py rerun > rerun/tables.txt
```

Running `python3 verify_tables.py` without an argument checks the supplied transcripts against the LaTeX source. The last digits of interval radii can depend on the numerical library build.

| Program | Scope |
|---|---|
| `verify_matrix_energy_v2.py` | Coefficients, matrix decompositions, Möbius column, squarefree correlations, sparse indices, rational approximation and integer vectors |
| `verify_endpoint.py` | First three zero ordinates and derivatives, 75,124 nonunit differences up to sign, and the largest eigenvalue of the product of three paths |
| `verify_norm_constant.py` | The Euler-product integral with the prime, quadrature and node-tail error bounds of Section 8.6 |
| `examples_v2.py` | Direct sums from prime powers and comparison with the first one and three pairs of residues |
| `norm_examples.py` | Independent evaluation by reduced denominators, including both norms and the arithmetic sum |
| `verify_tables.py` | All four tables, the four integer ratios and overlap of the five pairs of independently computed intervals |

## Citation

Hau Rava (2026), *Arithmetic Matrix Energy and the Riemann Hypothesis: Reduced denominators and sharp one-sided bound*, Version 2. [10.5281/zenodo.25395136](https://doi.org/10.5281/zenodo.25395136).
