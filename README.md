# Finite Fock Approximation of Wigner-Positive States

**Ao-Xiang Liu** · University of Chinese Academy of Sciences

[Read the manuscript and Supplemental Material](finite_fock_approximation.pdf) · [LaTeX source](finite_fock_approximation.tex) · [Bibliography](references.bib) · [Citation](#citation)

For any fixed finite number of modes, **every quantum state with a nonnegative Wigner function can be approximated in trace norm by states with finite photon-number support whose Wigner functions remain nonnegative everywhere**. The same sequence of deterministic channels works for every input. The convergence requires no bound on the mean photon number.

## Why the position of the cutoff matters

A photon-number cutoff is a natural way to study an oscillator on a computer. Even for a coherent state, however, keeping only vacuum and one photon gives a non-Gaussian pure state whenever the coherent amplitude is nonzero. Its Wigner function takes negative values. The fidelity of this approximation can be arbitrarily close to one.

This obstruction matters for the convex geometry of Wigner-positive states. [Cerf and collaborators, Conjecture 44](https://arxiv.org/pdf/2512.14820v2#page=37) asked whether mixtures of extreme states from finite Fock subspaces are dense in the full single-mode set. Corollary 1 answers this question for one mode and establishes the same conclusion for any fixed finite number of modes. For an extreme target, one can choose **one finite-support extreme state at each accuracy**.

## The optical construction

At a balanced beam splitter, a two-register input with positive partial transpose (PPT) gives a Wigner-positive state at the retained output. This implication follows from the commuting quadratures of the partially transposed input, as shown by [Zaw](https://doi.org/10.1103/PhysRevLett.133.050201). Theorem 1 constructs inputs for the converse approximation.

1. Add weak Gaussian displacement noise to the target. Pair it with a thermal state and apply the inverse balanced beam splitters. The thermal variance is chosen so that the joint input is PPT whenever the target is Wigner positive.
2. Project each input register locally onto at most $N$ total photons. These projections preserve PPT. If either fails, replace both registers with vacuum.
3. Mix the registers again and retain one output. Photon-number conservation bounds its total photon number by $2N$. As $N$ increases, the noise and the probability of a failed projection both vanish.

The resulting characterization is a **trace-norm closure**. It does not require an exact PPT preimage of the original state at a finite cutoff.

## Consequences and proofs

| Question | Result | Where to look |
| --- | --- | --- |
| How is the approximation implemented? | A deterministic optical channel and a separate construction using a number filter. The latter has an explicit uniform error bound at bounded mean energy. | Theorem 1 and Secs. S1, S2, S8 |
| Which extreme states are needed? | Finite Fock faces generate the full set. Decompositions of approximants to an extreme state concentrate on that state. | Corollary 1 and Sec. S9 |
| Can photon counting certify negativity without a source cutoff? | The two semidefinite hierarchies for weighted photon counts converge to a common threshold. A certified upper bound applies to the full oscillator space. | Corollary 2 and Sec. S3 |
| What happens at the two-photon threshold? | The only Wigner-positive state with two-photon probability $1/2$ is the equal mixture of vacuum and two photons. Approaching this probability forces trace-norm convergence to that mixture. | Lemma S2 and Theorem S3 |
| How much noise removes negativity? | Convergent bounds on generalized robustness for finite-support probes, an exact cost in the sector of at most one photon, and a separation of standard and generalized robustness. | Secs. S4–S7 |

For a general bounded observable, optimization over finite PPT inputs supplies lower bounds converging to the Wigner-positive supremum. The two-sided statement for weighted photon counts uses the hierarchies of [Chabaud, Emeriau, and Grosshans](https://arxiv.org/abs/2102.06193v6). Their upper and lower limits are defined on different function spaces. Phase averaging the finite-support approximants preserves the count probabilities and gives radial functions in the Schwartz class, proving equality of the limits.

## Reproduce the paper and checks

The [PDF](finite_fock_approximation.pdf) contains the Letter and references on pages 1–4 and all nine supplemental sections on pages 5–17. To rebuild it from the repository root, use a TeX installation with pdfLaTeX, REVTeX 4.2, BibTeX, TikZ, newtxmath and latexmk.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -no-shell-escape finite_fock_approximation.tex
```

Figure 1 is drawn in TikZ. The two pages of [single_rail_robustness.pdf](single_rail_robustness.pdf) supply Figs. S1 and S2, so rebuilding the paper requires no Python installation.

The [exact arithmetic check](verify_two_photon.py) uses the Python standard library. It evaluates the first Laguerre coefficients directly and checks the finite calculation in Lemma S2. The proof of the bound for all higher levels uses the monotonicity argument in that lemma. The [plotting script](single_rail_robustness.py) uses NumPy and Matplotlib and checks the highlighted robustness and displaced-parity values before writing the figures.

```sh
python3 verify_two_photon.py
python3 single_rail_robustness.py single_rail_robustness.pdf
```

## Citation

Please cite the manuscript and include the commit hash when referring to a particular version. The command `git rev-parse HEAD` gives the revision of a local checkout.

```bibtex
@unpublished{Liu2026FiniteFock,
  author = {Liu, Ao-Xiang},
  title  = {Finite {Fock} Approximation of {Wigner}-Positive States},
  year   = {2026},
  note   = {Manuscript with Supplemental Material},
  url    = {https://github.com/GLiuax/finite-fock-approximation-of-wigner-positive-states}
}
```
