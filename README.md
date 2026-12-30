# stateid

**English** | [简体中文](README.zh-CN.md)

**Evidence-based electronic-state identification from first-principles calculations, starting with ABACUS.**

`stateid` stands for electronic **state identification**. It combines symmetry,
spin, transition composition, and other physical evidence to explain what an
electronic state is and how strongly that assignment is supported. The name is
independent of a particular code, ground state, or defect. The package has not
yet been published to PyPI.

## Scope and current capabilities

The goal is to identify defect states, molecular states, and localized electronic
states in solids using energies, orbital and excited-state symmetry, spin,
transition composition, and localization. Tutorials explain the equations,
assumptions, and diagnostics as well as file handling. The initial focus is
**ABACUS**, with numerical physics separated from software-specific IO.

Version `0.2.0` assigns little-group irreps to KS orbital subspaces.
It computes spatial characters of Tamm–Dancoff approximation (TDA) excitons
at a specified momentum and evaluates $\langle S^2\rangle$ for spin-conserving TDA roots.
It also computes orbital Zeeman shifts and the $g$ factor of a bright exciton doublet
in a fixed-kernel approximation. [Derivation and ABACUS example](docs/exciton-zeeman.md)

These analyses use the data models in `stateid.models`. You can use the
[Python API](docs/io-formats.md#python-api) with data from any electronic
structure code that meets the input requirements.
The orbital command selects FHI-aims if the run directory contains `geometry.in`
and ABACUS otherwise. Set `reader` to `"aims"` or `"abacus"` in the JSON file
to override this choice. The TDA commands
read ABACUS output from static calculations and selected steps of fixed-cell
relaxations. See [Examples](#examples).

| Module | Implemented | Still needed |
|---|---|---|
| ABACUS wavefunction IO | Single-frame Γ real and multi-k complex LCAO text, including static spinors with or without SOC | Binary and appended frames |
| ABACUS metadata | Explicit-cell STRU, KPT.info, INPUT.info, SCF status/version for static runs and selected relaxation steps, Orbital AO labels and converged atomic moments | Implicit cells |
| FHI-aims orbital IO | ELSI CSC matrices on the SCF grid and text matrices along band paths for nonrelativistic, spin-unpolarized runs | Spin-polarized and relativistic calculations |
| Overlap IO | Legacy/modern text CSR S(R), single/multi-k S(k), NPY | Binary and other CSR dialects |
| LR eigenvector IO | Native ABACUS TDA energies and X at Γ or on explicit multi-k meshes, MPI shard reconstruction with an explicit layout, `stateid_npz` v1 exchange for X/Y | Native full-LR X/Y import, automatic MPI layout discovery |
| Symmetry | Bloch s/p/d AO maps, KS little-group irreps, SOC magnetic corepresentations, SOC-free spin-space groups and spinor characters with IRSSG and SSGReps, TDA exciton irreps at $q=0$ (ABACUS) and finite $q$ (PySCF or explicit sewing matrices), optional standard scalar IrRep labels | Full LR, spinor excitons |
| Harmonic conventions | AO order from labels, configurable real harmonics and Bloch phases, complex/real basis conversion, Γ s/p/d proper/improper operations and periodic atom mapping | Higher angular momentum and full Wigner D |
| Spin | Unrestricted-determinant ⟨S²⟩ and spin-conserving TDA root analysis at Γ or on equal-weight unreduced k meshes | Full-LR spin response and spin-flip amplitudes |

Unsupported formats and APIs explicitly raise `NotImplementedError` (or its IO
subclass `UnsupportedFormatError`). They do not guess matrix order or continue
with fabricated data.

The orbital workflow analyzes s/p/d KS states at one sampled k point in a primitive cell.
For ABACUS SOC spinors it reads the converged site moments, reports characters of unitary operations
and the spectra of squared antiunitary operations, and classifies the magnetic little-group corepresentations.
[Equations, CLI input and Si/Fe results](docs/magnetic-orbital-symmetry.md)

The exciton workflow uses an explicit k mesh closed under the little group of $q$.
The spin workflow requires an unreduced, equal-weight mesh for multi-k
calculations. [Orbital inputs](docs/tutorials/09-json-workflow.md) ·
[TDA inputs and MPI layout](docs/exciton-symmetry.md#8-运行分析) ·
[Spin inputs](docs/excited-state-spin.md#7-使用方法)

## Installation and quick start

Requires Python ≥ 3.10, NumPy, and SciPy. Sparse matrices use SciPy; tests use
standard-library `unittest`. From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python -m unittest discover -s tests -v
python examples/c3v_minimal.py
```

Expected example output:

```text
A1: characters=[1. 1. 1.], identified=A1
E: characters=[ 2. -1.  0.], identified=E
two parallel spins: <S^2>=2.0
```

You can also match numerical characters ordered by conjugacy class:

```python
from stateid.symmetry import match_characters

assert match_characters([1, 1, 1]).irrep == "A1"
assert match_characters([2, -1, 0]).irrep == "E"
assert not match_characters([2, -0.7, 0]).valid
```

These values are **representative characters or class averages**, rather than
sums over each class. Character matching alone checks compatibility; use
`analyze_c3v` to also validate subspace closure and group relations.

## Examples

The first three examples use JSON configuration files and ABACUS output.
Install the optional standard-label backend with `python -m pip install -e '.[labels]'`
for the first two examples. The NV⁻ example uses the base installation.
Save each JSON under the indicated filename and set `run_directory` to your
ABACUS run containing `OUT.<suffix>`. Relative paths start at the JSON file's
directory. The tables show rounded values from ABACUS runs archived locally.
Omit `-o` to print the full JSON report.

### Electronic characters at Γ in Cs₂AgInCl₆

Save as `bands.json`. The calculation uses complex LCAO text output
(`gamma_only=0`). `band_edges` selects the occupied and empty edges at the
requested k point from ABACUS energies and occupations.

```json
{
  "schema_version": 1,
  "task": "little_group",
  "run_directory": "./cs2agincl6",
  "suffix": "stateid",
  "kpoint": {"fractional": [0, 0, 0]},
  "selection": {"mode": "band_edges"},
  "labels": {"mode": "irrep", "kpoint_name": "GM"},
  "verify_hamiltonian": true
}
```

```bash
python -m stateid bands.json -o bands-report.json
```

| Γ subspace | Band numbers | Irrep | Inversion character | Inversion eigenvalues |
|---|---|---|---:|---|
| Valence edge | 45, 46 | `GM3+` ($E_g$) | +2 | +1, +1 |
| Conduction edge | 47 | `GM1+` ($A_{1g}$) | +1 | +1 |

Both band edges have even parity. [CLI and file requirements](docs/tutorials/09-json-workflow.md) ·
[Cs₂AgInCl₆ calculation notes](examples/cs2agincl6-workflow.md)

### Exciton characters in LiF

Save as `exciton.json`. This PBE/TDA run uses a $2\times2\times2$ mesh
and singlet roots. The inner list selects a complete root subspace with
one-based indices. `total_state` includes the reference determinant's character.

```json
{
  "run_directory": "./lif",
  "suffix": "stateid",
  "channel": "singlet",
  "roots": [[1, 2, 3]],
  "labels": "irrep",
  "scope": "total_state"
}
```

```bash
python -m stateid.exciton_workflow exciton.json -o exciton-report.json
```

| Roots | Energy per root (eV) | Total spatial irrep | Inversion character | Inversion eigenvalues |
|---|---:|---|---:|---|
| 1–3 | 8.973838 | `GM4-` ($T_{1u}$) | −3 | −1, −1, −1 |

The lowest three singlet roots form one odd-parity spatial multiplet at
$q=0$. [Exciton derivation and LiF inputs](docs/exciton-symmetry.md#本地-lif-多-k-实测)

For finite momentum, `read_pyscf_tda(td, kshift=...)` reads one sector of a solved
periodic restricted PySCF calculation into `TDAData`. Pass it to the same
`analyze_exciton()` workflow used for ABACUS.
The two-atom LiF example calculates the $E$ doublet and the one-dimensional $A_1$ branch
along Γ–X and checks odd inversion parity for the lowest doublet at X.

```bash
python -m pip install -e '.[symmetry]' pyscf==2.15.1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/pyscf_lif_finite_q.py > lif-q-report.json
```

The report includes the paired electron and hole momenta, each operation’s character
and eigenvalues, and the closure residual. [Finite-momentum derivation and results](docs/finite-q-exciton-symmetry.md)

The [exciton QGT workflows](docs/exciton-qgt.md) obtain the quantum metric and
Berry curvature of an isolated root or root group from finite-momentum TDA
amplitudes and ABACUS Wannier90 band overlaps, or from a single sector's
nonorthogonal AO and TDA response. The [benchmark](examples/exciton_qgt.py)
compares both methods on periodic H₂ and a two-dimensional interacting model.

### Optical and one-phonon selection rules in LiF

The [LiF example](examples/lif_phonon_selection.py) uses the [included ABACUS
orbitals, TDA amplitudes and displacement forces](tests/fixtures/lif_phonons/).
It counts independent couplings for exciton scattering and resolves the allowed
light polarizations for direct and phonon-assisted transitions.

```bash
python -m pip install -e '.[phonons,labels]'  # Python >= 3.11 for phonopy
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/lif_phonon_selection.py
```

For the lowest L doublet, phonon bands 3–4 allow light polarized along
or perpendicular to [111]. Band 6 allows only perpendicular polarization.
`analyze_phonon_modes` also accepts supplied eigenvector columns without
phonopy or a force-constant calculation. [Phase conventions, partial modes
and selection rules](docs/phonon-selection-rules.md)

### Orbital Zeeman splitting of an exciton doublet

The [periodic H₃⁺ fixture](tests/fixtures/zeeman_h3/) includes KS velocities and
two degenerate singlet roots from one ABACUS run. The velocity reader checks
the crystal, k order and KS gauge against the TDA reference.

```python
from stateid.io import AbacusReader, read_abacus_velocity
from stateid.workflows import analyze_exciton_zeeman

run = "tests/fixtures/zeeman_h3"
frame = AbacusReader().read_tda(run, channel="singlet")
energies, velocities = read_abacus_velocity(f"{run}/librpa.d", frame)
result = analyze_exciton_zeeman(frame, energies, velocities, roots=[1, 2])
print(result.slopes, result.g_factor)  # [-0.24863387  0.24863387]  0.49726773...
```

The sign follows the circular absorption channels for a field along $+z$.
For a closed-shell pyabacus-call calculation, use
`stateid.io.read_pyabacus_velocity(ground, frame)` to compute the KS velocities
in memory without a LibRPA export. The same velocities can be reused across
finite-$q$ sectors, where the projection gives the unsigned splitting.
[Magnetic moments, optical transitions and finite-$q$ inputs](docs/exciton-zeeman.md)

### Spin contamination in an NV⁻ TDA calculation

Save as `spin.json`. This seven-atom Γ-point model uses the first evaluated
relaxation geometry (`step=0` in the native files). `target_spin` is $S$,
so 1 sets the triplet comparison value $S(S+1)=2$.

```json
{
  "run_directory": "./nv7",
  "suffix": "ABACUS",
  "channel": "openshell",
  "step": 0,
  "roots": [1, 2, 3],
  "target_spin": 1
}
```

```bash
python -m stateid.spin_workflow spin.json -o spin-report.json
```

The reference has $M_S=1$ and $\langle S^2\rangle=2.055175$ in units of $\hbar^2$.

| Root | Energy (eV) | $\langle S^2\rangle$ | `target_s2_excess` |
|---|---:|---:|---:|
| 1 | 0.647590 | 3.788460 | +1.788460 |
| 2 | 0.906964 | 2.024334 | +0.024334 |
| 3 | 0.906965 | 2.024334 | +0.024334 |

Root 1 has the largest deviation from the triplet value, indicating significant
spin contamination in this $M_S=1$ model. [Spin derivation and NV⁻ validation](docs/excited-state-spin.md#开壳层-nv-七原子模型)

### Spin-space groups in coplanar Mn₃Sn

The example supplies lattice vectors, fractional coordinates and Cartesian site moments in JSON. With the `spin-space` extra installed and `STATEID_SSGREPS_ROOT` pointing to a v0.2.0 checkout, run

```bash
python -m stateid examples/mn3sn-spin-space.json -o mn3sn-report.json
```

IRSSG identifies spin-space group `194.1.6.1.P` and magnetic space group `Cmc'm'` (BNS `63.463`). At A, SSGReps `r1`, `r2` and `r3` match IRSSG `A2`, `A1` and `A3`, with dimensions 2, 2 and 4. The same command accepts an ABACUS SCF directory to project actual SOC-free spinor bands. [JSON input](examples/mn3sn-spin-space.json) · [Installation, conventions and Fe band example](docs/spin-space-groups.md)

### Inversion characters and spin from NumPy arrays

This [Python example](examples/generic_workflows.py) constructs `OrbitalData`
and `TDAData` from NumPy arrays for a triclinic cell. It uses the same
[analysis functions](docs/io-formats.md#python-api) as the JSON commands.

```bash
python -m pip install -e '.[symmetry]'
python examples/generic_workflows.py
```

The s and p orbitals have inversion characters of +1 and −1, respectively.
The singlet excitation has an inversion character of −1 and ⟨S²⟩ = 0.

### Inversion characters of H₂ at Γ

With the symmetry dependencies installed, run `python -m stateid examples/aims_h2.json`
for the full report or `python examples/aims_h2.py` for the inversion characters.
The [FHI-aims example](tests/fixtures/aims_h2/README.md) uses the supplied
band files for a basis of 1s, 2p and 3d orbitals on each H atom.
The bonding state has an inversion character of +1 and the
antibonding state has an inversion character of −1.

### Band edges of Si on a 3×3×3 mesh

Run `python -m stateid examples/aims_si_k333.json` to read the ELSI matrices at (1/3, 1/3, 0)
or `python examples/aims_si_k333.py` for all four symmetry-inequivalent
k points of diamond Si. The [FHI-aims data and example](tests/fixtures/aims_si_k333/README.md)
show how the Bloch phase enters the overlap check at (1/3, 1/3, 0).

## Bloch symmetry and general little groups

Optional backends are installed separately:

~~~bash
python -m pip install -e '.[symmetry]'  # spgrep
python examples/bloch_little_group.py
python -m pip install -e '.[labels]'    # versioned IrRep + irreptables adapter
python examples/bloch_little_group.py --irrep-labels
~~~

The workflow is `build_bloch_ao_operation` → `spgrep_irreps` /
`find_little_group` → `analyze_little_group`. It includes the atom-dependent
Bloch phase and checks metric preservation, closure, and nonsymmorphic
projective multiplication before decomposing characters. Geometry discovery
through `symmetry_from_structure` does not establish electronic invariance.

`c3v_labels` maps Gamma or zero-translation C3v little-group irreps to A1/A2/E; `irrep_labels` assigns BCS names at
table-covered maximal k points. Local IDs such as `irrep_0` are not standard
labels. The IrRep adapter is isolated and version-pinned because it uses an
internal API. `project_sewing_matrix` provides two-sided cross-k projection
without treating its trace as a character.

See the [formula and API tutorial](docs/tutorials/07-bloch-little-group.md)
and [implementation plan](docs/development/bloch-symmetry-plan.md).

## Legacy/modern CSR and multiple k points

The two CSR formats use different header adapters and share the numerical
parser for values, column indices, and row pointers. `RealSpaceMatrix` is a
backend-neutral sparse X(R) container for S or H; it does not convert units.

```python
from stateid.io import AbacusReader
from stateid.io.csr import read_csr

sr = read_csr("path/to/sr_nao.csr")  # Also reads legacy data-SR-sparse_SPIN0.csr
kpoints = [[0, 0, 0], [0.25, 0, 0], [0.5, 0.25, 0]]  # Reciprocal fractional coordinates
Sk = sr.to_k(kpoints)               # (nk, nao, nao)
S_gamma = sr.to_k([0, 0, 0])        # (nao, nao)

reader = AbacusReader()
Sk_checked = reader.read_overlap("path/to/sr_nao.csr", format="abacus_csr",
                                 kpoints=kpoints)  # Hermitian/positive-definite checks per k
orbitals = reader.read_wavefunctions("path/to/wfs1k1_nao.txt", spin="alpha")
```

The default cell gauge matches pyATB.

$$X(k)=\sum_R e^{+2\pi i k\cdot R}X(R).$$

There is no k weight or division by the number of R vectors, and individual
X(R) blocks need not be Hermitian. Files with multiple ionic frames require
an explicit `frame=0,1,...` (segment index, not the original step label).
Wavefunction-header `k_cartesian` values are Cartesian coordinates in
**2π/lat0 units**, not reciprocal fractional coordinates. Convert them with
`k_cartesian_to_fractional(k_cartesian, lattice_vectors)`.
See the [IO contract](docs/io-formats.md) and
[multi-k tutorial](docs/tutorials/04-csr-multik.md).

## Representations and characters

Orbitals are stored as columns:

$$|\psi_n\rangle=\sum_\mu|\phi_\mu\rangle C_{\mu n},\qquad
S_{\mu\nu}=\langle\phi_\mu|\phi_\nu\rangle.$$

For active AO coefficient transformations T, define

$$\hat R|\phi_\nu\rangle=\sum_\mu|\phi_\mu\rangle T_{\mu\nu}(R),\qquad
M_{\mu\nu}(R)=\langle\phi_\mu|\hat R|\phi_\nu\rangle=(ST)_{\mu\nu}.$$

If $C^\dagger SC=I$, the subspace representation and character are

$$D(R)=C^\dagger M(R)C=C^\dagger ST(R)C,\qquad
\chi(R)=\operatorname{Tr}D(R).$$

Choose `operator_kind="coefficient"` for T or `"matrix_element"` for M.
**This definition of M is not interchangeable with every object named M in
ABACUS source code.**

For an unnormalized subspace, form $G=C^\dagger SC$ and $Q=CG^{-1/2}$, then
use Q in place of C. A singular G requires a different subspace selection;
the library never silently drops orbitals. The AO coefficient projector is
$P=QQ^\dagger S$. Closure is measured by

$$\epsilon_R=\frac{\|T(R)Q-QD(R)\|_S}{\sqrt d},\qquad
\|A\|_S^2=\operatorname{Tr}(A^\dagger SA).$$

Only a complete invariant subspace with small residuals supports an exact
irrep assignment. Strain or Jahn–Teller distortions may remove C3v symmetry;
loosening tolerances does not restore it.

### Analyze a complete degenerate subspace

E is a two-dimensional irrep. A solver can return any unitary mixture of a
degenerate pair, $C'_E=C_EU$. Consequently,

$$D'(R)=U^\dagger D(R)U,\qquad \operatorname{Tr}D'(R)=\operatorname{Tr}D(R).$$

Individual orbital shapes, diagonal matrix elements, and x/y labels depend on
the selected basis. The complete subspace character does not. A single real E
component generally leaks into the other component under rotation.

| C3v | E (identity) | 2C3 | 3σv |
|---|---:|---:|---:|
| A1 | 1 | 1 | 1 |
| A2 | 1 | 1 | −1 |
| E | 2 | −1 | 0 |

Multiplicities are computed as

$$n_\alpha=\frac16\sum_c|c|\chi_\alpha(c)^*\chi(c).$$

The code checks nonnegative integer multiplicities and reconstruction error.
Reducible representations such as A1+E are reported without forcing a single
irrep label.

## Spin: interpreting ⟨S²⟩

For an integer-occupied, collinear unrestricted Slater determinant,

$$\frac{\langle\hat S^2\rangle}{\hbar^2}
=M_S^2+\frac{N_\alpha+N_\beta}{2}
-\sum_{ij}|(C_\alpha^\dagger SC_\beta)_{ij}|^2,\qquad
M_S=\frac{N_\alpha-N_\beta}{2}.$$

Pure singlets, doublets, and triplets have values 0, 3/4, and 2. The interface
requires **all occupied spatial orbitals** in both spin channels. A single KS
orbital or `nspin=2` cannot establish triplet character. For UKS, this is a
diagnostic of the auxiliary determinant, rather than a measurement of the exact
interacting state. An expectation value alone does not generally prove spin
purity.

For spin-conserving TDA, `tda_singles_s2` evaluates the singles
wavefunction directly from cross-spin orbital overlaps and coherent
amplitudes. Run `python -m stateid.spin_workflow spin.json` on matching
ABACUS outputs to compare each root with the reference and a target spin.
`tda_s2` also accepts a supplied absolute operator. Full LR requires a
separate response prescription. See the [derivation and ABACUS examples](docs/excited-state-spin.md).

## NV⁻ validation

A seven-atom NV⁻ PBE calculation validates the scalar C/S/H path across eight
k points. [Non-Γ tutorial](docs/tutorials/08-real-abacus-nv.md) ·
[Analysis script](examples/abacus_non_gamma.py) ·
[Regression data](tests/fixtures/nv_non_gamma/README.md)

Testing the $^3E$ assignment at the larger NV⁻ relaxation endpoints requires
the total spatial representation and independent spin evidence at the same
geometry. The archived endpoints provide geometry, energies, and transition
dipoles. Root projection still requires the matching full orbital and TDA
outputs. [NV⁻ tutorial](docs/tutorials/03-nv-minus.md) ·
[Endpoint audit](docs/exciton-symmetry.md#10-nv-222ddh-终点与一行命令)

## ABACUS TDA transition composition

`read_transition_analysis` reads thresholded `trans_analysis_*_tda.dat` files,
preserving original weights and spin/band labels. These are composition reports,
not complete X vectors or automatic irrep/spin assignments. Usage and real NV⁻
root-pair composition results are in the
[transition tutorial](docs/tutorials/05-transitions.md).

## Γ AO operations and TDA root subspaces

`read_ao_labels` reads ABACUS `Orbital`: its first column is a zero-based atom
index, and its m column is a real-harmonic component index converted to signed
m. Data-row order is the AO row order of C.

`build_gamma_ao_operation` uses explicit fractional positions, row-vector
lattice vectors, and active Cartesian operations to build Γ-point T for s/p/d
shells. It returns atom mappings, lattice return vectors, and geometric errors.
Explicit-cell STRU parsing and optional symmetry discovery are available. Validate
T†ST and orbital closure separately.

`analyze_tda_c3v` supports one or two complete spin-conserving ph product blocks
without materializing a ph² matrix. It derives the reference phase from
explicitly supplied complete alpha/beta occupied representations and returns
root orthonormality, reference phases, closure, group relations, and character
diagnostics. Thresholded composition tables cannot replace complete X. Full-LR
X/Y and automatic spin-multiplicity inference are unsupported. See the
[AO/TDA tutorial](docs/tutorials/06-ao-tda-symmetry.md).

## Roadmap and repository layout

1. Extend ABACUS format coverage and AO rotations beyond s/p/d.
2. Extend excited-state analysis to full LR response and SOC.
3. Validate the larger NV⁻ relaxation endpoints against complete matched outputs.
4. Add other software backends as the data model stabilizes.

```text
stateid/
├── README.md / README.zh-CN.md
├── LICENSE
├── pyproject.toml
├── src/stateid/
│   ├── models/      # Shared data models
│   │   ├── __init__.py
│   │   ├── basis.py      # AOLabel, BasisConvention
│   │   ├── structure.py  # Structure
│   │   └── data.py       # KPointData, OrbitalData, LRData, TDAData
│   ├── io/          # File readers and backend adapters
│   ├── realspace.py # Sparse X(R) and arbitrary-k Fourier transforms
│   ├── symmetry/    # Representations, C3v, harmonics, AO and TDA operations
│   ├── spin/        # Determinant S² and TDA contractions
│   ├── workflows/   # KS, exciton and spin analyses
│   ├── exciton_workflow.py
│   └── spin_workflow.py
├── examples/c3v_minimal.py
├── tests/          # Mathematical invariants, error paths, and IO fixtures
└── docs/
    ├── abacus-conventions.md
    ├── io-formats.md
    ├── development/
    └── tutorials/  # Derivations, diagnostics, and physical evidence chains
```

Most detailed tutorials are currently in Chinese. Local ABACUS reference paths,
commits, and conventions are recorded in
[the convention notes](docs/abacus-conventions.md). Development has not modified
ABACUS source or copied its C++ implementation into this project. New readers can
supply the arguments for `analyze_orbitals` or a `TDAData` instance.
The optional `OutputReader` protocol describes
individual file operations.

## License

[MIT License](LICENSE), copyright © 2026 maki49.
