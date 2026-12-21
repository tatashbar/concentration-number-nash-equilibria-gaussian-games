# Concentration of the Number of Nash Equilibria in Gaussian Bimatrix Games Across the Full Correlation Range

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Tohid Atashbar. Version 1.2, 18 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25365353 (all versions). Version 1.2: https://doi.org/10.5281/zenodo.25400960 . Version 1.1: https://doi.org/10.5281/zenodo.25370632 . Version 1.0: https://doi.org/10.5281/zenodo.25365354

Changes in version 1.2: the abstract, the related-work part of the introduction and the reference list name the sixth text of the series, "The Dimension Limit for the Number of Nash Equilibria in Gaussian Bimatrix Games" (version 1.0), which proves conditions that any failure of convergence of the means a_n(r) must satisfy and does not prove convergence; the abstract and the reference list cite the current versions of the other texts (Gaussian 1.5, finite-variance 1.3, payoff correlation 1.4, correlation -9/20 1.1), and the two statements of the payoff-correlation text used in Corollary 7.8 are cited from its version 1.4 (same numbers as in version 1.3). There is no change in the mathematics, the programs or the results.

Changes in version 1.1: the abstract, the related-work part of the introduction and the reference list name the fifth text of the series, "The Typical Number of Nash Equilibria in Gaussian Bimatrix Games at Correlation -9/20" (version 1.0), which proves with computer assistance that the means converge at r = -9/20 and on an open interval about it; the abstract and the reference list cite the current versions of the Gaussian text (1.4) and of the finite-variance text (1.2), and they cite version 1.3 of the payoff-correlation text, whose statement numbers are now used (Theorem 5 of version 1.1 is Theorem 6 of version 1.3, Theorems 17 and 18 are Theorems 18 and 19, Corollary 19 is Corollary 20; Theorem 1 is unchanged). There is no change in the mathematics, the programs or the results.

## What this is

A paper (`paper/concentration_number_nash_equilibria_gaussian_games.pdf`, with its LaTeX source `paper/concentration_number_nash_equilibria_gaussian_games.tex`, one file with the reference list inside), three small programs that test algebraic identities and exact counts used in the paper, and their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the three programs (Python 3 with SymPy, or the standard library only).
- `results/`: the saved output of each program.
- `replay.sh`, `build.sh`, `requirements.txt`: the replay of the programs, the typesetting of the paper and the pinned Python package.

## What the paper proves

Consider an n x n bimatrix game whose cells are independent and whose two payoffs in each cell are standard Gaussian with correlation r, -1 <= r <= 1 (r = -1 is zero sum, r = 1 identical payoffs). N_n(r) counts all pure and mixed Nash equilibria, L_n(r) = (1/n) log N_n(r) and a_n(r) is the expectation of L_n(r). Statement numbers are those of version 1.0.

1. **Theorem 1.1 (concentration on the closed interval).** For every h > 0, sup over r in [-1,1] of Pr{L_n(r) - a_n(r) > h} <= C e^{-cn} and of Pr{a_n(r) - L_n(r) > h} <= C e^{-c n^nu}, with constants depending only on h. Along every deterministic sequence r_n in [-1,1], L_n(r_n) - a_n(r_n) -> 0 almost surely, under any coupling across sizes, and in every finite L^p; if liminf a_n(r_n) > 0, the L^p distance is O(n^{-1/2}). *Status: proved in the text, without computer assistance.*
2. **Theorem 1.2 (continuity and simultaneous upper deviations).** The functions b_n(tau, r) = log E N_n(r)^tau / (n tau), with b_n(0, r) = a_n(r), are jointly equicontinuous on [0,T] x [-1,1] for every finite T. When all games of one size are coupled by the same two Gaussian matrices, the probability that L_n(r) - a_n(r) > h for some regular correlation r is at most C_h e^{-c_h n}. *Status: proved in the text, without computer assistance.*
3. **Corollary 8.1.** Convergence of the means a_n on a dense subset of (-1,1) is equivalent to their uniform convergence on [-1,1] to a continuous limit, and to convergence in probability of L_n(r_n), along every deterministic sequence r_n -> r, to a deterministic limit depending only on r. *Status: proved in the text.*
4. **Corollary 7.8 (a uniform gap from the mean count).** On each compact subset of (-1,1], with probability at least 1 - Ce^{-cn}, no regular correlation r in it has N_n(r) >= e^{-an} E N_n(r). *Status: proved given two public statements of the companion text "Payoff Correlation and the Typical Number of Nash Equilibria", version 1.4 (its Theorem 1, growth and separation, and Theorem 6, the exponent of the mean).*
5. The comparison of a_n with the best single support size (bound (29) in Section 6) is proved given weighted versions of Theorems 3.1, 4.1 and 5.1 that the text only sketches. No other statement uses it.

## What is not proved

- That the means a_n(r) converge. The paper reduces this to convergence on a dense subset of (-1,1).
- Any simultaneous lower bound over correlations: the bound that holds simultaneously at all regular correlations concerns upward deviations only.
- The values of the constants and of the exponent nu of the lower tail.
- The weighted versions of Theorems 3.1, 4.1 and 5.1 used for bound (29) (sketch only).

## Programs

The programs are finite tests of algebra and exact counts on examples. They prove nothing; the probabilistic statements rest on the proofs in the paper.

| Program | What it checks | Paper |
|---|---|---|
| `code/check_projection.py` | the one-column update and its reverse form, the operator K_M with tr(K_M M) = k - 1, the rank-one formulas for the new strategies and the identity P_M = (norm(g)^2/n) D_M, on 60 rational examples with support sizes 3 to 6 and r in {-1, -3/5, 0, 3/5, 1} | Section 4 |
| `code/chart_check.py` | the covariance of the two paired contrast systems, the Jacobian of the fixed-sum chart and the regression identities behind Lemma 7.5, on 60 exact cases including r = -1 and r = 1, and 12 Jacobians | Section 7 |
| `code/count_examples.py` | all pairs of supports of equal size in 40 four-action games with integer inputs (exact arithmetic in Q(sqrt 319)), including the table of Section 8 | Sections 1 and 8 |

**Rerun.** Python 3 with SymPy 1.14.0 ([requirements.txt](requirements.txt)); `count_examples.py` needs only the standard library. Install SymPy into the interpreter that `python3` starts: the script runs Python in isolated mode, which ignores user-site packages and PYTHONPATH. From the top folder of the repository:

```bash
bash replay.sh
```

It verifies the SHA-256 manifest, reruns the three programs into a new temporary directory and compares each output with `results/` byte for byte after removing CR line ends (Windows Python writes CR LF). The run takes about a minute and a quarter. The saved outputs were produced with Python 3.11.0 and SymPy 1.14.0 on Windows (CR removed) and agree byte for byte with an earlier run under Python 3.12 and SymPy 1.14.0.

**Rebuild the PDF**: `bash build.sh` runs pdfLaTeX three times in a new directory and checks the log for undefined references and overfull boxes. It needs only standard packages (amsmath, amssymb, amsthm, booktabs, array, geometry, hyperref, lmodern); no bibliography program is needed.

## Related texts

- **The Typical Number of Nash Equilibria in Gaussian Bimatrix Games** (independent Gaussian payoffs, the case r = 0; computer-assisted proof of the typical rate): https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games , DOI https://doi.org/10.5281/zenodo.25341317 (all versions).
- **Finite-Variance Universality for the Typical Number of Nash Equilibria** (independent payoffs from a general law with finite variance): https://github.com/tatashbar/finite-variance-universality-nash-equilibria , DOI https://doi.org/10.5281/zenodo.25362771 (all versions).
- **Payoff Correlation and the Typical Number of Nash Equilibria** (Gaussian payoffs correlated within each cell: the exponent of the mean, growth and separation, concentration for |r| bounded away from 1): https://github.com/tatashbar/payoff-correlation-typical-number-nash-equilibria , DOI https://doi.org/10.5281/zenodo.25363143 (all versions).
- **The Typical Number of Nash Equilibria in Gaussian Bimatrix Games at Correlation -9/20** (Gaussian payoffs of within-cell correlation -9/20: computer-assisted proof that the means a_n(r) converge at r = -9/20, to a constant in (0.1981269210, 0.1981269238), and on an open interval about -9/20 of unspecified length): https://github.com/tatashbar/typical-number-nash-equilibria-correlation-minus-9-20 , DOI https://doi.org/10.5281/zenodo.25370097 (all versions).
- **The Dimension Limit for the Number of Nash Equilibria in Gaussian Bimatrix Games** (Gaussian payoffs correlated within each cell: conditions that any failure of convergence of the means a_n(r) must satisfy; it does not prove convergence, and whether the limit exists at every correlation remains open): https://github.com/tatashbar/dimension-limit-nash-equilibria-gaussian-games , DOI https://doi.org/10.5281/zenodo.25400153 (all versions).

## How to cite

Atashbar, T. (2026). *Concentration of the Number of Nash Equilibria in Gaussian Bimatrix Games Across the Full Correlation Range.* Version 1.2, 18 December 2026. https://doi.org/10.5281/zenodo.25365353 (all versions); https://github.com/tatashbar/concentration-number-nash-equilibria-gaussian-games. See `CITATION.cff`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line; see the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
