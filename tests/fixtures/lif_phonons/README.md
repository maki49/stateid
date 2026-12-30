# LiF excitons and finite displacements

[Run the analysis](../../../examples/lif_phonon_selection.py) with the optional
`phonons` and `labels` dependencies. Both datasets use rocksalt LiF with
$a=7.610276335515$ Bohr, primitive lattice rows $a(0,1,1)/2$ and cyclic
permutations, Li at the origin and F at $(1/2,1/2,1/2)$ in fractional coordinates.
Both calculations used ABACUS LCAO, PBE, a 100 Ry cutoff, fixed occupations,
`nspin 1`, `symmetry -1`, SG15 ONCV PBE 1.0 pseudopotentials and Orb-v2
`Li_gga_7au_100Ry_4s1p.orb` and `F_gga_7au_100Ry_2s2p1d.orb`.
The lattice entries differ by $8.02\times10^{-7}$ Å or less between files
because the electronic adapter and the ABACUS structure reader use slightly
different Bohr conversions.

## Electronic inputs in `tda.npz`

The [ABACUS v3.11.0-beta13 run](../../../docs/exciton-symmetry.md#本地-lif-多-k-实测)
(`8055f67f2`, local archive `.real-tests/lif-exciton-k222-lapack-20261121`)
supplied the six scalar KS columns per k on the full Γ-centered $2\times2\times2$
mesh, converged to `scf_thr 1e-9`. For all three momenta, naolab
`3f935708e1ea671d8e63cee320861db606cb78b6` read those same orbitals with
`PeriodicOrbitals` and solved the singlet PBE TDA problem in their original gauge.

```python
roots = FiniteQTDA(ground, q, kernel="pbe", nocc=5, nvirt=1).solve(nroots=12, solver="direct")
frame = roots.to_stateid()
```

The archive contains the primitive lattice in Å, fractional sites, AO labels
(atom, $l$, radial index, signed $m$), `c[k,ao,band]`, `s[k,ao,ao]`, fractional
k points, weights and 40 zero-based transition rows. For each prefix `GM`, `L`,
`X` it stores the actual folded q, electron k indices, the 12 columns of X,
energies in eV and eigensolver residuals in Ry (maximum $2.37\times10^{-15}$ Ry
or less). The example projects complete multiplets from this window.
The Γ energy of the lowest three spatially degenerate roots is 8.973835 eV here,
compared with 8.973838 eV in the independent native ABACUS LR solution.
No external solver or ABACUS installation is required to repeat the projection.

## Vibrational inputs in `phonopy_params.yaml`

Phonopy 4.14.0 generated the two symmetry-independent 0.01 Å displacements
along [011] in a $2\times2\times2$ primitive supercell (16 atoms) with Li
and F masses 6.94 and 18.9984 u. ABACUS v3.11.0-beta11 (`511ede997`)
computed the forces on a Γ-centered $2\times2\times2$ **supercell** k mesh
with `nbands 48`, `scf_thr 1e-10` and `cal_force 1`. Both SCFs converged.
The phonopy ABACUS force parser subtracted the net force per atom.
The YAML stores lengths in Å and forces in eV/Å. Load using its own units.
The example uses the traditional force-constant fit with symmetrization,
without Born charges or a non-analytic correction. These small meshes and
the narrow electronic window serve as symmetry tests. No convergence of
frequencies, exciton energies or linewidths is implied.
