# Sharp Thresholds for Pass@k Gradient Ascent and Inversion in RLVR

Peiwei Wu and Qian Peng · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

[Manuscript](main.pdf) · [Source](main.tex) · [Finite certificates](verify.py) · [Formal proofs of Theorems 1 and 2](formal-proofs.tar.gz)

The [first public deposit](https://doi.org/10.5281/zenodo.25747800) contains the original two-theorem paper. The present manuscript also treats the transition at linear pilot budgets, the cost of sharing samples, and complete finite certificates. The first deposit does not contain these extensions or the formal proof archive.

## What is measured

A rule multiplies a prompt gradient estimate by a weight that depends on the number of successes in an independent binomial sample. For success probabilities at most $1/k$, two prompts suffice to test the worst local direction under spectral bounds on the prompt gradient Gram matrix. A zero-success indicator is the unique optimal nonnegative rule up to positive scale.

The signed problem fixes the scale and minimizes the second moment in a strict relative error band. Write $D\log D=\log(1/\tau)$ for tolerance $\tau$, and suppose $(k-1)/(mD)$ tends to a finite positive $\rho$ as $D$ grows. Theorem 2 gives the cost exponent when $D^2=o(m)$. Section 7 proves that $D=o(m)$ suffices and computes the different exponent when $m$ is proportional to $D$. At $m=\lceil D\rceil$ and $\rho=1$ the exponent is two. It is one at the same $\rho$ with $m/D$ tending to infinity.

Section 7.4 prices a baseline-free score update reusing all $m+1$ draws. Section 7.5 allows a common baseline depending on the number of successes among the other trials. The normalized cost is group size times the second moment of the update relative to that of one reward-weighted score. For centered scores the same window exponent holds if, at $1/k$ and $(1-1/D)/k$, the squared norm of the mean score conditional on success is a fraction $e^{-o(D)}$ of the conditional second moment. Two score laws with the same success scores attain the two extremes in (18) and differ in cost by a factor of order $D^5$. The ascent guarantee concerns an expected direction at a single parameter value.

A hard cap on independent pilot trials also covers randomized stopping below the cap, by averaging over the padded sample at each count. With only an expected budget and no hard cap, an inverse probability weight achieves the exact target at window cost of order $(k-1)/m$. Section 8.4 gives a matching order bound as the tolerance vanishes.

## Reproduce the paper and the rational bounds

Use Tectonic with its standard LaTeX bundle and Python 3.8 or later. Run the integrity check before compiling because PDF build metadata can change.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B verify.py
tectonic main.tex
~~~

The source includes the figure and bibliography. The script uses only the standard library with assertions enabled. All witness nodes are rational numbers stored in the script. It solves the kernel systems, rounds outwards, isolates every interior extremum and checks both bounds for each row of Table 1. An endpoint criterion extends the bounds to the entire window. The script also checks inversions, rejects perturbations that preserve both endpoints, and tests the identities and boundary examples on finite inputs. Direct enumeration checks the conditional means, baseline cancellation and noise terms for small groups. The general estimates have analytic proofs in the paper.

## Scope of the formal proofs

The archive contains the proof sources, pinned dependencies manifest, exported proof terms, two recorded verification runs and instructions for replay. Its eight root statements cover both numbered theorems as printed. The formal proof of Theorem 2 uses Taylor truncation and equally spaced differences. The sharper comparison in (3), the second-order correction, the results of Section 7 and the certificates in Section 8 lie outside those statements.

~~~sh
tar -xzf formal-proofs.tar.gz
shasum -a 256 -c formal-proofs/manuscript.sha256
(cd formal-proofs && shasum -a 256 -c SHA256SUMS)
~~~

The unpacked scope guide maps each conclusion to its source. The recorded checks refer to the unchanged formal proofs. The manuscript digest links this copy to the same two theorem statements.
