# Sharp Eliashberg pairing bounds: replay supplement

This paper bounds the temperature for linear pairing onset when the electronic density of states (DOS) varies with energy. On a positive reflected normal branch, imposing the relative real equation as well as the imaginary equation gives a tighter ceiling than imposing the imaginary equation alone, even for asymmetric finite bands. A pairing-only repulsion of the form specified below leaves the tighter bound in place.

The results concern linear onset, not a measured transition temperature or an exact-Hamiltonian transition. A positive normal branch is not guaranteed in general. Theorem 1 guarantees a full centered branch at every positive temperature if the DOS is even about the chosen center and the real integrals converge there or are taken in symmetric principal value. Its uniqueness result is for the imaginary widths at that fixed center, not for normal branches in general. The results do not show that the instability set has a single boundary temperature, and the corresponding exact positive-temperature ceiling for an underlying Hamiltonian remains open.

Corresponding author: Davis Rens, davisrens@gmail.com.

The scalar model uses a “nonnegative, essentially bounded DOS, nonzero on a set of positive measure and extended by zero outside the band” and a nonnegative phonon measure on positive frequencies with finite positive coupling and second moment. Section II of the preprint states: “We assume an isotropic interaction independent of electronic energy, the same DOS and phonon kernel in the normal and anomalous equations, and initially no Coulomb term.” There is no Coulomb term in Theorems 1 to 3; Corollary 4 adds one only to the pairing equation, on the same normal branch as in Theorem 3.

The linear onset temperature $T_{\rm lin}$ is the supremum of temperatures where the top of the linear pairing spectrum exceeds one, or zero if there are none. Its energy scale is $k_B T_{\rm lin}$, with $k_B$ the Boltzmann constant. The normalized phonon scale is $\sqrt{N_{\max}J}$: $N_{\max}$ is the essential supremum of the DOS, $J=M/N_{\rm ref}$, $M$ is the second moment of the phonon measure, and $N_{\rm ref}$ is the positive reference DOS used to normalize the interaction.

Figure 1 compares the two ceilings. Table 1 gives the conditions for each result and where to find it in the [preprint](https://doi.org/10.5281/zenodo.24364879).

![Two strict upper bounds on linear onset as a function of the normalized phonon scale](figures/finiteband-ceilings.png)

**Figure 1.** Blue shows the self-consistent ceiling from Theorem 3, also obtained for the centered branch in Theorem 1. Its slope $0.18272625$ is rounded up from $C_\infty=\sqrt{g(2)}/(2\pi)$, where $g(2)$ is the top eigenvalue of the scalar soft-kernel operator. Orange shows the Theorem 2 ceiling with slope $1/(\pi\sqrt{2})$. These are strict bounds at positive normalized phonon scale, not measurements or onset predictions. The origin is only the limiting endpoint. Source: Eqs. (1) to (5), (11), (20), and (23) of the preprint.

**Table 1. Results at a glance.** All four results share the DOS and phonon assumptions above.

| Result | Conditions | Conclusion | Status and source |
| :-- | :-- | :-- | :-- |
| Theorem 1: centered branch | At a fixed common center. No Coulomb term. For the full-branch guarantee: “the DOS is even there and the real normal integrals converge or are defined by symmetric principal value at that center.” No monotonicity of the DOS is required. | Positive imaginary widths exist and are unique at every positive temperature for the fixed center, not necessarily across branches. Under the additional conditions, those widths give a full centered branch solving both normal equations. The strict ceiling is $k_B T_{\rm lin}<C_\infty\sqrt{N_{\max}J}$. A positive DOS limit at the center gives a nonempty instability set. Finite symmetric bands approach the ceiling without attaining it. | proved, §II, Eq. (3); §VI for sharpness |
| Theorem 2: prescribed reflected shifts | For arbitrary bounded DOS and arbitrary reflected real shifts on a positive normal branch. No Coulomb term. The branch satisfies the imaginary normal equation (6); no relative real equation is required. | $k_B T_{\rm lin}<\sqrt{N_{\max}J}/(\pi\sqrt{2})$. Sharpness is proved only in the relaxation that allows independent DOS weights in $[0,1]$ at each frequency. | proved, §II, Eq. (4); §V, Eq. (20) |
| Theorem 3: self-consistent DOS | On every positive reflected normal branch satisfying Eqs. (6) and (22), with the relative sum defined by ordinary convergence in Matsubara order. Eq. (6) is the imaginary normal equation; Eq. (22) is the relative real equation. No Coulomb term. Finite DOS mass suffices for the real integrals on such a branch; for infinite mass we require the defined relative equation, not an absolute real shift. No bandwidth, shape, branch uniqueness, or branch continuity assumption is needed. | $k_B T_{\rm lin}<C_\infty\sqrt{N_{\max}J}$. Genuinely asymmetric finite bands approach the ceiling without attaining it. | proved, computer-assisted, §V, Eqs. (6), (22), and (23); §VI for sharpness |
| Corollary 4: pairing-only repulsion | Keep the phonon input, the DOS and the positive reflected normal branch of Theorem 3, including Eqs. (6) and (22). Subtract a Coulomb term $V=\Lambda^*\mu^*\Lambda$ from the full-line gap operator. The Coulomb term acts on the anomalous self-energy only. Here $\mu^*$ is a bounded positive-semidefinite form on the DOS-weighted electronic space, and $\Lambda$ sums over the full Matsubara line using the same normal-branch weights and real cutoff factors, the same in the left and right vertex factors, that are uniformly bounded. | The same strict ceiling holds: $k_B T_{\rm lin}<C_\infty\sqrt{N_{\max}J}$. | proved, conditional, §V, Eq. (29) |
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
