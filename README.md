# Primes of the form $ax^2+by^6$ and elliptic curves of prime conductor

**Tseng** · [Paper (PDF)](primes_x2_plus_y6.pdf) · [LaTeX source](primes_x2_plus_y6.tex)

For each fixed pair of coprime positive integers $a,b$ and all sufficiently large $X$, Theorem 1.1 gives a lower bound of order $X^{2/3}/(\log X)^{1651}$ for the number of distinct primes in $[X/4,X)$ of the form $ax^2+by^6$, with $x$ and $y$ positive integers.

For each root number $\varepsilon\in\{-1,1\}$ and each residue class $c\in\{11,19\}$ modulo $24$, Theorem 1.2 gives the same lower bound for distinct primes $p\in[X/4,X)$ with $p\equiv c\pmod{24}$ that occur as conductors of elliptic curves over $\mathbb{Q}$ with root number $\varepsilon$ and minimal discriminant $-p$.

## Build the paper

From the repository root, run

```sh
tectonic primes_x2_plus_y6.tex
```

With a TeX Live installation, use `latexmk -xelatex primes_x2_plus_y6.tex`. The source includes the bibliography and the Appendix A program listing.

## Reproduce the finite sieve bounds

The [Python script](supplement/check.py) reproduces the simplex and Dickman bounds in Sections 3 and 4 and checks that the final sieve margin exceeds $0.017$ after accounting for the excluded bands. It uses exact arithmetic and requires Python 3.8 or later with only the standard library.

```sh
python3 -IBS supplement/check.py
```

The last three lines give the two numerators, both with denominator $10^{15}$, and the check result.

```text
Simplex numerator 931573742239957
Dickman numerator 192254036282
All integer checks passed
```

**AI disclosure.** The author selected the research topic. Artificial intelligence completed all mathematical derivations, proofs, and writing.
