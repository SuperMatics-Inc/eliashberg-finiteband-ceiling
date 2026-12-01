# Readable revision

Status: README-only. The repository and the inspected paper bundle contain no manuscript LaTeX. No manuscript text or PDF was rewritten and no proofs were moved. Manuscript build, log, and page-layout checks do not apply.

## Changes

- The README states the shared model assumptions, reports the strict ceilings and branch conditions, and points to the corresponding preprint sections and equations. Sharpness in the independent-weight relaxation is distinguished from sharpness within the original model.
- The overview and Theorem 1 row distinguish existence of the full centered branch under the even-DOS and real-integral conditions from uniqueness of the imaginary widths at a fixed center. Neither conclusion establishes existence or uniqueness of a normal branch in general.
- Round 3 uses §II's wording for the shared DOS and phonon kernel and explicitly excludes a Coulomb term from each of Theorems 1 to 3. Corollary 4 retains the same normal branch and subtracts the Coulomb term only in pairing.
- The Theorem 3 row identifies the imaginary normal equation (6) and the relative real equation (22), and retains the published wording on ordinary convergence in Matsubara order and the finite- and infinite-DOS-mass cases. The published hypothesis text in §§II and V was checked against the existing validated paperpipe bundle for Zenodo 24364879. The preprint, figure exports, replay files, citation metadata, and pinned figure-build epoch were not changed in round 3.
- The Corollary 4 row specifies the full-line operator $V=\Lambda^*\mu^*\Lambda$ and its same-branch, pairing-only conditions. It cites §V, Eq. (29); Eqs. (30) and (31) concern the different case of dynamical screening.
- The README defines both axes before the figure, identifies the origin as a limiting endpoint, and links the published records. The affiliation and disclosure are unchanged; the byline uses `davisrens@gmail.com`. `CITATION.cff` still describes the published software snapshot; there is no separate BUILD file.
- The plot uses the preprint's Eqs. (1) to (5), (11), (20), and (23), not measured or replay data. The blue slope `0.18272625` is rounded up from the exact $C_\infty$; the orange slope is $1/(\pi\sqrt{2})$.
- Run `python figures/make_readme_figure.py` to regenerate both exports. The generator pins `SOURCE_DATE_EPOCH=1795952141` (the `origin/main` snapshot timestamp used for comparison). The recorded exports use Matplotlib 3.11.2. No replay run is needed to generate the plot.
- `MANIFEST.sha256` covers every other tracked file, using repository-relative paths and SHA-256 over the archived bytes. The manifest does not hash itself.

## Pages and PDF

- Unchanged public preprint: [`finiteband-ceiling.pdf`](https://zenodo.org/records/24364879/files/finiteband-ceiling.pdf) (DOI [10.5281/zenodo.24364879](https://doi.org/10.5281/zenodo.24364879)), 14 pages before and after, 220,088 bytes, SHA-256 `00c82582b3b0f7cded2002cb06b97888ba71ae1bc9e539bcd8918a2bf8419c11`.
- New figure PDF: `figures/finiteband-ceilings.pdf`, 1 page, 27,659 bytes, SHA-256 `438c54d3f4b7700d88b62929e4d3bbb29f4723a97c027664d58b2127f6744821`.
- New README PNG: `figures/finiteband-ceilings.png`, 1200 × 800 pixels, 93,755 bytes, SHA-256 `8d4e4ca859e3b0ef992319e52338111218193e5a2fd3e891e41801c040ed61fe`.

## Verbatim check

No manuscript theorem environments exist in either repository tree, so a manuscript statement diff is not applicable. The tracked Lean statements and all other replay files match `origin/main`, as do CI and citation metadata. The README disclosure matches `origin/main` byte for byte.

Checks (from the repository root before commit):

```sh
git -C . diff --exit-code origin/main -- replay/ .github/workflows/ci.yml CITATION.cff
python - <<'PY'
from pathlib import Path
from subprocess import check_output

original = check_output(['git', '-C', '.', 'show', 'origin/main:README.md'])
revised = Path('README.md').read_bytes()

def disclosure(text):
    return [line for line in text.splitlines(keepends=True)
            if line.startswith(b'AI agents contributed proofs,')]

assert len(disclosure(original)) == 1 and disclosure(original) == disclosure(revised)
print('README disclosure byte-identical to origin/main.')
for ref in ('origin/main', 'HEAD'):
    paths = check_output(['git', '-C', '.', 'ls-tree', '-r', '--name-only', ref]).decode().splitlines()
    assert not [p for p in paths if p.lower().endswith('.tex')
                or (p.lower().endswith('.pdf') and not p.startswith('figures/'))]
print('No manuscript TeX or manuscript PDF in origin/main or HEAD.')
PY
```

The Git diff exited 0 with no output. The Python check exited 0:

```text
README disclosure byte-identical to origin/main.
No manuscript TeX or manuscript PDF in origin/main or HEAD.
```

## Statement corrections

None. The README now states the existing results and their hypotheses; no manuscript or Lean statement changed.
