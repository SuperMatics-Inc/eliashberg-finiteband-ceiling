# Sharp Eliashberg pairing bounds: replay supplement

This paper gives bounds on linear pairing onset when the electronic density of states varies with energy. It proves a sharp ceiling for a positive reflected normal branch that satisfies both normal equations, including asymmetric finite bands. A second bound needs only the imaginary normal equation, while a pairing-only positive-semidefinite repulsion preserves the self-consistent bound under additional conditions.

The results concern linear onset, not a measured transition temperature or an exact-Hamiltonian transition. They do not guarantee that a positive normal branch exists, that it is unique, or that the instability set has a single boundary temperature. The corresponding exact positive-temperature ceiling for an underlying Hamiltonian remains open.

Corresponding author: Davis Rens, davisrens@gmail.com.

![Two strict upper bounds on linear onset as a function of the normalized phonon scale](figures/finiteband-ceilings.png)

**Figure 1.** The blue line is the self-consistent bound from Theorem 3, with coefficient $C_\infty=\sqrt{g(2)}/(2\pi)\approx0.18272625$. The orange line is the bound from Theorem 2, with coefficient $1/(\pi\sqrt{2})\approx0.22507908$. Here $N_{\max}$ is the essential supremum of the density of states, $J=M/N_{\rm ref}$ is the normalized phonon second moment, and $g(2)$ is the top eigenvalue of the scalar soft-kernel operator. The lines are strict upper bounds, not measurements or onset predictions. Source: the model definitions and bound formulas in Eqs. (1) to (5), (11), (20), and (23) of the manuscript; no data points are plotted.

| Main result | Hypotheses and qualifier | Status |
|---|---|---|
| Theorem 1, centered branch | Fixed common center; positive imaginary normal widths; the full normal equations are covered when the DOS is even about the center and the real integrals converge or use symmetric principal value. DOS monotonicity is not required. | proved |
| Theorem 2, prescribed reflected shifts | Arbitrary bounded DOS and reflected shifts satisfying the imaginary normal equation; the relative real equation is not required. Its coefficient is sharp in the relaxation with independent DOS weights in $[0,1]$ at each frequency. | proved |
| Theorem 3, self-consistent DOS | Every positive reflected normal branch satisfying both normal equations, with the relative sum defined by ordinary convergence in Matsubara order. No bandwidth, DOS shape, branch uniqueness, or branch continuity assumption is needed. | proved, computer-assisted |
| Corollary 4, pairing-only repulsion | Theorem 3 branch and both normal equations; subtract a bounded positive-semidefinite term only in the pairing equation, with matching, uniformly bounded real vertices. | proved, conditional |
| Exact-Hamiltonian positive-temperature ceiling | This paper neither proves nor refutes the corresponding exact-model statement. | open |

The figure can be regenerated with `python figures/make_readme_figure.py`. The companion manuscript source was not present in this repository; this README and its formula-based figure are the available readable summary.

Research record: [Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://supermatics.io/research/finiteband-ceiling).

Davis Rens, SuperMatics Inc. ([ORCID](https://orcid.org/0000-0001-5839-5197)).

This repository accompanies the preprint [Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://doi.org/10.5281/zenodo.24364879). The archived software release is [10.5281/zenodo.24364881](https://doi.org/10.5281/zenodo.24364881). The DOI links resolve after the records are published.

The paper concerns linearized scalar Migdal–Eliashberg onset under its stated positive-branch and self-consistency hypotheses. It does not establish a general bound beyond those hypotheses, or identify the linear onset with a thermodynamic transition in every model.

## Replay

From `replay/`, run Python 3 on `g3x_replay.py`, `g3x_independent.py`, `asym_guard.py`, `transfer_cutoff.py`, `screening_replay.py`, `window.py`, and `closure.py`. These use exact rational arithmetic and include the specified mutant checks. `qmc_conversions.py` is a separate floating-point convention cross-check requiring SciPy; its tolerance comparison is not a rigorous error bound.

With the toolchain in `replay/lean-toolchain`, `lake exe cache get` followed by `lake build` checks `Core.lean` and `Finite.lean` using the pinned manifest. These files formalize finite algebraic components, not the full paper theorem. See the paper for definitions, hypotheses, and the proof.

The replay code and Lean sources are licensed under Apache-2.0. The paper is distributed separately. The source snapshot is from manuscript commit `b12338aad5`.

AI agents contributed proofs, certificates, code, Lean sources and manuscript drafts and edits under the author's direction and review.

## How to cite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24364879.svg)](https://doi.org/10.5281/zenodo.24364879)

For citation, see the associated Zenodo records: [Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://doi.org/10.5281/zenodo.24364879); [Supplement to Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://doi.org/10.5281/zenodo.24364881).

See [CITATION.cff](CITATION.cff) for citation metadata.
