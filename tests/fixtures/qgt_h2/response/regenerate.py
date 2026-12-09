"""Regenerate the H2 RPA benchmark inputs from the 30-point NSCF run and its numerical 1s AO."""

import argparse
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from pyabacus.ModuleGint import GridIntegrator

from abacus_io import cell_geometry, load_orbitals, read_k_mesh, read_k_wavefunctions, read_stru
from stateid.io import read_mmn
from stateid.qgt import project_kernel


def periodic_ao(grid, n, px, *, derivative=False):
    """Fold image-resolved AO samples into u and du/d(fractional kx)."""
    u = np.empty((n**3, grid.nao), complex)
    du = np.empty_like(u) if derivative else None
    for tile in grid.tiles(512):
        pts = tile.points
        fx = np.unravel_index(np.arange(pts.start, pts.stop), (n,)*3)[0] / n
        u[pts] = 0
        if derivative:
            du[pts] = 0
        for image in tile.images:
            prefactor = 2j*np.pi*(image.translation[0] - fx)
            value = np.exp(px*prefactor)[:,None] * image.values
            u[pts, image.orbitals] += value
            if derivative:
                du[pts, image.orbitals] += prefactor[:,None] * value
    return u, du


def density_spectrum(fields, n, volume):
    field = fields.reshape(n, n, n, -1)
    return (np.sqrt(volume)/n**3 * np.fft.fftn(field, axes=(0,1,2))).reshape(n**3, -1)


def rpa_coulomb(qx, n, reciprocal):
    """Closed-shell singlet Hartree in Ry and its fractional Qx derivative on a fixed cutoff shell."""
    miller = np.stack(np.meshgrid(*[np.fft.fftfreq(n)*n]*3, indexing="ij"), axis=-1)
    p = (miller + [qx,0,0]) @ reciprocal
    p2 = np.sum(p*p, axis=-1)
    keep = (p2 <= 140) & (p2 > 0)
    v, dv = np.zeros_like(p2), np.zeros_like(p2)
    v[keep] = 16*np.pi / p2[keep]
    dv[keep] = -32*np.pi * (p[keep] @ reciprocal[0]) / p2[keep]**2
    return v.ravel(), dv.reshape(1, -1)


def generate(run, orbital, output, repeats=0):
    out = run / "OUT.h2"
    points, _ = read_k_mesh(out)
    c, e, _ = map(np.asarray, zip(*(read_k_wavefunctions(out/f"wfk{i+1}_nao.txt")
                                    for i in range(len(points)))))
    lattice, sites, species = cell_geometry(read_stru(run/"STRU"))
    n, fine = 36, 80
    def grid(size):
        return GridIntegrator(lattice, sites, species, load_orbitals([orbital]), (size,)*3)
    coarse_grid, fine_grid = grid(n), grid(fine)
    volume = np.linalg.det(lattice)
    reciprocal = 2*np.pi*np.linalg.inv(lattice).T
    mesh = read_mmn(out/"h2.mmn", kpoints_fractional=points, band_indices=range(2)).mesh
    holes = np.array([[0.,0,0], [1/3,0,0], [-1/3,0,0]])
    hole_ids = [mesh.locate(k)[0] for k in holes]
    hole_ao = [periodic_ao(coarse_grid, n, k[0])[0] for k in holes]
    steps = [.04,.02,.01,.005]
    qs = np.array([.2, *[.2+sign*h for h in steps for sign in (-1, 1)]])
    def integrals(q, *, derivative=False, spectral_reference=False):
        pairs, dpairs, densities, indices, gaps = [], [], [], [], []
        connections, grams = [], []
        for i, k in enumerate(holes):
            electron = k + [q,0,0]
            ic, _ = mesh.locate(electron)
            iv = hole_ids[i]
            indices.append(ic)
            u, du = periodic_ao(coarse_grid, n, electron[0], derivative=derivative)
            v = hole_ao[i]
            def density(ket):
                return density_spectrum(v.conj()[:,:,None]*ket[:,None,:]/np.sqrt(3), n, volume)
            pairs.append(density(u))
            if spectral_reference:
                direct = (v @ c[iv,:,0]).conj() * (u @ c[ic,:,1]) / np.sqrt(3)
                densities.append(density_spectrum(direct, n, volume))
                gaps.append(e[ic,1] - e[iv,0])
            if derivative:
                dpairs.append(density(du))
                uf, df = periodic_ao(fine_grid, fine, electron[0], derivative=True)
                connections.append((uf.conj().T @ df) * (volume/fine**3))
                grams.append((df.conj().T @ df) * (volume/fine**3))
        vq, dvq = rpa_coulomb(q, n, reciprocal)
        f = np.column_stack(pairs)
        if derivative:
            w, dw = project_kernel(f, np.column_stack(dpairs)[None], vq, dvq)
        else:
            w, dw = f.conj().T @ (vq[:,None]*f), None
        eigenpairs = None
        if spectral_reference:
            rho = np.column_stack(densities)
            eigenpairs = np.linalg.eigh(np.diag(gaps) + rho.conj().T @ (vq[:,None] * rho))
        return w, dw, connections, grams, indices, eigenpairs

    energies, roots, partners, kernels = [], [], [], []
    for sector, q in enumerate(qs):
        w, gradient, b, j, indices, (ev, x) = integrals(q, derivative=sector == 0, spectral_reference=True)
        energies.append(ev)
        roots.append(x)
        partners.append(indices)
        kernels.append(w)
        if sector == 0:
            dw, connections, grams = gradient, b, j
    np.savez_compressed(output, holes=holes, kpoints=points, c=c, e=e, q=qs, steps=steps,
                        electrons=partners, hole_indices=hole_ids, energies=energies, x=roots,
                        connection=connections, derivative_gram=grams, kernel=kernels,
                        kernel_gradient=dw, lattice=lattice)
    if repeats:
        # Same preloaded NSCF, grids and valence samples. Time only the additional
        # AO/kernel quadratures needed for each route; the normal benchmark times contractions.
        for label, nodes, derivative in (("finite", [qs[0], qs[-2], qs[-1]], False),
                                         ("analytic", [qs[0]], True)):
            times = []
            for _ in range(repeats):
                start = perf_counter()
                for q in nodes:
                    integrals(q, derivative=derivative)
                times.append(perf_counter()-start)
            print(f"{label} AO/kernel quadrature, median of {repeats}: {median(times):.4f} s")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("orbital", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--benchmark-repeat", type=int, default=0)
    args = parser.parse_args()
    generate(args.run, args.orbital, args.output, args.benchmark_repeat)
