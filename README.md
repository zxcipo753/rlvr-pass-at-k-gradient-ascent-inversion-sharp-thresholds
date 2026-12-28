# Sharp Thresholds for Pass@k Gradient Ascent and Inversion in RLVR

**Peiwei Wu and Qian Peng** · v1.0.0 · December 28, 2026  
Sole corresponding author — Qian Peng, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verifier](verify.py) · [Citation](CITATION.cff) · [Archive metadata](.zenodo.json) · [Repository](https://github.com/zxcipo753/rlvr-pass-at-k-gradient-ascent-inversion-sharp-thresholds)

A step along the Pass@1 gradient can lower Pass@k. The paper opens with two prompts for which this happens and asks which weights, computed from an independent pilot count, guarantee a positive ascent margin. The three signed rules in Table 1 reverse the negative Pass@k derivative in that example.

## Reproduce the finite results

Run the commands from this directory. Check the distributed files before rebuilding. The [SHA-256 manifest](SHA256SUMS.txt) covers the paper, source, verifier, README and citation record. The archive metadata and the manifest itself are excluded.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B verify.py
```

On GNU systems use `sha256sum -c SHA256SUMS.txt` for the first command. The verifier needs Python 3.9 or later with assertions enabled. It uses the standard library and embedded rational witnesses, so it runs offline without an optimizer or additional data. Python 3.9.6 and 3.12.16 produced identical output and exit status 0. The last line is

```text
PASS RWI-C7B-03 / R13-B3 (finite certificates only)
```

### Expected endpoint costs

Each row uses $m=12$ trials. Bounds on the infimum $M$ at $p=1/k$ are rounded outwards. The relative gap is below $10^{-15}$ before rounding. The last column counts negative entries among the 13 weights of the feasible rule.

| $k$ | $\sqrt{\kappa}$ | Lower bound | Upper bound | Negative entries |
| ---: | ---: | ---: | ---: | ---: |
| 49 | 1024 | 3.54566361253868677 | 3.54566361253868678 | 11 |
| 193 | 491520 | 4573.38169097242419 | 4573.38169097242420 | 10 |
| 769 | 440401920 | 1784311591.82507079 | 1784311591.82507080 | 9 |

The verifier isolates all interior stationary points of the relative weight and bounds the error on the entire window. Each test also rejects a perturbed polynomial that passes both endpoint checks. Other checks cover positive prompt masses, threshold equality, 1,074 nonnegative rules, five likelihood Gram matrices, 15 minimum-energy examples and 54 bounds on the full sum in equation (10).

## Reading the paper

**Uniform ascent.** Let $n=k-1$, $1\le m<n$, $J\sim\mathrm{Bin}(m,p)$ and $w(p)=\mathbb E_p b_J$. For $I\preceq G\preceq\kappa I$ with $\kappa>1$, Theorem 1 gives the exact margin. It is positive precisely when some scale $\gamma>0$ satisfies

$$
\sup_{0\le p\le 1/k}\left|\frac{\gamma w(p)}{(1-p)^n}-1\right|<\tau,
\qquad \tau=\frac{2\sqrt{\kappa}}{\kappa+1}.
$$

Paying only for zero successes gives the smallest possible ratio of maximum to minimum relative weight among nonnegative rules with positive minimum. That ratio is $(k/n)^{n-m}$.

**Signed cost.** Fix $\gamma=1$ in the open band and define $D\ln D=\ln(1/\tau)$ with $D>1$. As $\kappa\to\infty$, $D^2=o(m)$ and $n/(mD)\to\rho\in(0,\infty)$, Theorem 2 gives $\ln M/D\to\rho$ for $\rho\le1$ and $\ln M/D\to1+\ln\rho$ for $\rho\ge1$. The optimal worst-window cost divided by $M$ tends to one.

**Equation (14).** Let $E$ be the certificate energy and $L$ a lower bound on the signed sum in Section 7.1. Use $M\ge L^2/E$ only for $E>0$ and $L>0$. If $E=0$, $v\ne0$ and $L\ge0$, the open band is infeasible and $M=+\infty$, including at $L=0$. All three tabulated certificates have positive energy.

The general results are proved analytically. The verifier checks finite claims. The model concerns local expected progress and the second moment of the pilot weight. It gives no finite-step convergence guarantee or bound on the second moment of a full stochastic gradient.

## Build the paper

Use pdfLaTeX with Latin Modern, the AMS packages, geometry, booktabs, microtype and hyperref. The source is self-contained. Two passes resolve the cross-references. To keep build files separate, run

```sh
mkdir -p build
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=build main.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=build main.tex
```

The rebuilt paper is in `build/main.pdf`. The distributed PDF was compiled with TeX Live 2026. Different TeX installations may produce different PDF bytes.
