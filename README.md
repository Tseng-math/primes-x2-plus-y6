# Prime values of $ax^2+by^{2k}$ for $1\le k\le18$

**Tseng** · [Paper (PDF)](primes_x2_plus_y6.pdf) · [LaTeX source](primes_x2_plus_y6.tex)

For each fixed pair of coprime positive integers $a,b$ and each integer $1\le k\le18$, the main theorem gives a lower bound of order $X^{1/2+1/(2k)}/(\log X)^{C_k}$ for the number of distinct primes in $[X/4,X)$ of the form $ax^2+by^{2k}$, with $x$ and $y$ positive integers. The exponents are $C_1=1$ and $C_k=401$ for $2\le k\le18$.

Theorem A extends the result to positive definite rational binary quadratic forms evaluated at $(x,y^k)$, subject to locally admissible congruences. Theorem B gives a lower bound of order $X^{2/3}/(\log X)^{401}$ for distinct primes $p\in[X/4,X)$ in any fixed reduced arithmetic progression that occur as conductors of elliptic curves over $\mathbb{Q}$ with prescribed root number, minimal discriminant $-p$ and trivial rational torsion. Chapter 16 also gives the same order of lower bound for primes $p$ for which $3$ divides the class number of $\mathbb{Q}(\sqrt{-p})$.

## Build the paper

From the repository root, run

```sh
tectonic primes_x2_plus_y6.tex
```

With a TeX Live installation, use `latexmk -xelatex primes_x2_plus_y6.tex`. The source includes the bibliography.

## Reproduce the finite sieve bounds

The [computational supplement](supplement/) verifies the finite inequalities in Chapter 4, *A minorant for the common comparison range*. It requires Python 3.8 or later (standard library only) and a C++17 compiler supporting signed 128-bit integers, signed-overflow trapping and the undefined-behaviour sanitizer. The default compiler is `clang++`; set the environment variable `CXX` to select a compatible alternative. Keep Python and C++ assertions enabled.

From the repository root, run

```sh
python3 -IBS supplement/check.py
```

The [verification script](supplement/check.py) runs the checks in dependency order, compiles the C++ programs and combines the resulting bounds. Generated tables and executables are confined to a temporary directory. No external data or third-party Python packages are required.

| File | Description |
| --- | --- |
| [`check.py`](supplement/check.py) | Verification entry point and aggregation of the bounds |
| [`weights.txt`](supplement/weights.txt) | Nonzero pair and triple interpolation nodes |
| [`vertices.py`](supplement/vertices.py) | Node conditions and the five-part inequality |
| [`stopping.py`](supplement/stopping.py) | Upper bounds for the stopping thresholds |
| [`short.cpp`](supplement/short.cpp) | All-high terms through arity four |
| [`slices.cpp`](supplement/slices.cpp) | Remaining all-high terms through arity seventeen |
| [`pairs.h`](supplement/pairs.h) | Pair interpolation shared by the all-high computations |
| [`triples.cpp`](supplement/triples.cpp) | Integration of the triple deduction over all arities |

Each row of `weights.txt` contains `h` or `t`, the sorted coordinates in units of $1/288$, and a positive weight in units of $1/10000$. The supplement verifies a minimum five-part score of $2160004/360000$ and a limiting integral loss bounded above by $0.99579579063117270$. The final line of a successful run is

```text
Total upper bound 99579579063117270 / 100000000000000000
```

**AI disclosure.** The author selected the research problem. Artificial intelligence developed the mathematical arguments and proofs, wrote the manuscript, and prepared the computational supplement.
