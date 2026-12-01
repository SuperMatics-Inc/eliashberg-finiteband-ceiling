# Sharp Eliashberg pairing bounds: replay supplement

This paper bounds the temperature for linear pairing onset when the electronic density of states (DOS) varies with energy. On a positive reflected normal branch, imposing both normal equations gives a tighter ceiling than imposing just the imaginary equation, even for asymmetric finite bands. A pairing-only repulsion of the form specified below leaves the tighter bound in place.

The results concern linear onset, not a measured transition temperature or an exact-Hamiltonian transition. A positive normal branch is not guaranteed in general. Theorem 1 guarantees a full centered branch at every positive temperature if the DOS is even about the chosen center and the real integrals converge there or are taken in symmetric principal value. Its uniqueness result is for the imaginary widths at that fixed center, not for normal branches in general. The results do not show that the instability set has a single boundary temperature, and the corresponding exact positive-temperature ceiling for an underlying Hamiltonian remains open.

Corresponding author: Davis Rens, davisrens@gmail.com.

All four results use a scalar isotropic model with a nonzero, nonnegative, essentially bounded electronic DOS and a nonnegative phonon measure on positive frequencies with finite, strictly positive coupling and second moment. The normal and pairing equations use the same DOS and the same interaction, which does not depend on electronic energy.

The linear onset temperature $T_{\rm lin}$ is the supremum of temperatures where the top of the linear pairing spectrum exceeds one, or zero if there are none. Its energy scale is $k_B T_{\rm lin}$, with $k_B$ the Boltzmann constant. The normalized phonon scale is $\sqrt{N_{\max}J}$: $N_{\max}$ is the essential supremum of the DOS, $J=M/N_{\rm ref}$, $M$ is the second moment of the phonon measure, and $N_{\rm ref}$ is the positive reference DOS used to normalize the interaction.

Figure 1 compares the two ceilings. Table 1 gives the conditions for each result and where to find it in the [preprint](https://doi.org/10.5281/zenodo.24364879).

![Two strict upper bounds on linear onset as a function of the normalized phonon scale](figures/finiteband-ceilings.png)

**Figure 1.** Blue shows the self-consistent ceiling from Theorem 3, also obtained for the centered branch in Theorem 1. Its slope $0.18272625$ is rounded up from $C_\infty=\sqrt{g(2)}/(2\pi)$, where $g(2)$ is the top eigenvalue of the scalar soft-kernel operator. Orange shows the Theorem 2 ceiling with slope $1/(\pi\sqrt{2})$. These are strict bounds at positive normalized phonon scale, not measurements or onset predictions. The origin is only the limiting endpoint. Source: Eqs. (1) to (5), (11), (20), and (23) of the preprint.

**Table 1. Results at a glance.** The model assumptions above apply to Theorems 1 to 3 and Corollary 4.

| Result | Conditions | Conclusion | Status and source |
| :-- | :-- | :-- | :-- |
| Theorem 1: centered branch | Fixed common center. The full-branch guarantee additionally requires a DOS even about that center and real integrals that converge there or are taken in symmetric principal value. No DOS monotonicity is required. | Positive imaginary widths exist and are unique at every positive temperature for the fixed center, not necessarily across branches. Under the additional conditions, those widths give a full centered branch solving both normal equations. The strict ceiling is $k_B T_{\rm lin}<C_\infty\sqrt{N_{\max}J}$. A positive DOS limit at the center gives a nonempty instability set. Finite symmetric bands approach the ceiling without attaining it. | proved, §II, Eq. (3); §VI for sharpness |
| Theorem 2: prescribed reflected shifts | Positive reflected normal branch with prescribed real shifts, satisfying the imaginary normal equation. No relative real equation is required. | $k_B T_{\rm lin}<\sqrt{N_{\max}J}/(\pi\sqrt{2})$. Sharpness is proved only in the relaxation that allows independent DOS weights in $[0,1]$ at each frequency. | proved, §II, Eq. (4); §V, Eq. (20) |
| Theorem 3: self-consistent DOS | Positive reflected normal branch satisfying both normal equations, with the relative sum converging in ordinary Matsubara order. No Coulomb term. No assumption on bandwidth, DOS shape, branch uniqueness, or branch continuity. | $k_B T_{\rm lin}<C_\infty\sqrt{N_{\max}J}$. Genuinely asymmetric finite bands approach the ceiling without attaining it. | proved, computer-assisted, §V, Eqs. (6), (22), and (23); §VI for sharpness |
| Corollary 4: pairing-only repulsion | Same phonon input, DOS, and positive reflected normal branch as in Theorem 3, satisfying both normal equations. Subtract $V=\Lambda^*\mu^*\Lambda$ only in the pairing equation on that branch. Here $\mu^*$ is a bounded positive-semidefinite form on the DOS-weighted electronic space, and $\Lambda$ sums over the full Matsubara line using the same normal-branch weights and matching, uniformly bounded real cutoffs. | The same strict ceiling holds: $k_B T_{\rm lin}<C_\infty\sqrt{N_{\max}J}$. | proved, conditional, §V, Eq. (29) |
| Exact-Hamiltonian positive-temperature ceiling | Underlying Hamiltonian, rather than the linearized scalar equations. | Neither proved nor refuted here. | open, §VI |

Regenerate Figure 1 with `python figures/make_readme_figure.py`. The [vector PDF](figures/finiteband-ceilings.pdf) and [repository checksums](MANIFEST.sha256) are included.

Research record: [Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://supermatics.io/research/finiteband-ceiling).

<!-- AFFILIATION: confirm with Davis at submission -->
Davis Rens, SuperMatics Inc. ([ORCID](https://orcid.org/0000-0001-5839-5197)).

This repository accompanies the preprint [Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://doi.org/10.5281/zenodo.24364879). The archived software release is [10.5281/zenodo.24364881](https://doi.org/10.5281/zenodo.24364881).

The paper concerns linearized scalar Migdal-Eliashberg onset under its stated positive-branch and self-consistency hypotheses. It does not establish a general bound beyond those hypotheses, or identify the linear onset with a thermodynamic transition in every model.

## Replay

From `replay/`, run Python 3 on `g3x_replay.py`, `g3x_independent.py`, `asym_guard.py`, `transfer_cutoff.py`, `screening_replay.py`, `window.py`, and `closure.py`. These use exact rational arithmetic and include the specified mutant checks. `qmc_conversions.py` is a separate floating-point convention cross-check requiring SciPy; its tolerance comparison is not a rigorous error bound.

With the toolchain in `replay/lean-toolchain`, `lake exe cache get` followed by `lake build` checks `Core.lean` and `Finite.lean` using the pinned manifest. These files formalize finite algebraic components, not the full paper theorem. See the paper for definitions, hypotheses, and the proof.

The replay code and Lean sources are licensed under Apache-2.0. The paper is distributed separately. The source snapshot is from manuscript commit `b12338aad5`.

AI agents contributed proofs, certificates, code, Lean sources and manuscript drafts and edits under the author's direction and review.

## How to cite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24364879.svg)](https://doi.org/10.5281/zenodo.24364879)

For citation, see the associated Zenodo records: [Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://doi.org/10.5281/zenodo.24364879); [Supplement to Sharp Eliashberg pairing bounds for an energy-dependent density of states](https://doi.org/10.5281/zenodo.24364881).

See [CITATION.cff](CITATION.cff) for citation metadata.
