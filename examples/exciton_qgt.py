"""Compare two QGT algorithms on the same smooth, interacting nonorthogonal AO model."""

import argparse
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from scipy.linalg import block_diag, eigh

from stateid.io import read_mmn
from stateid.io.csr import read_csr
from stateid.qgt import (AOGeometry, BandLinks, BandWindow, TransitionWindow, assemble_tda_response,
                         bloch_gradient,
                         differentiate_bands, exciton_overlap, finite_difference_qgt)
from stateid.qgt.overlaps import TransitionBlock
from stateid.workflows import analyze_analytic_exciton_qgt


class Model:
    """Two relative k points, three moving AOs in six dimensions, one valence and two conduction bands."""

    def __init__(self):
        rng = np.random.default_rng(19)
        def sample(n, m):
            return (rng.normal(size=(n, m)) + 1j*rng.normal(size=(n, m))) / np.sqrt(n)
        def hermitian(n):
            a = sample(n, n)
            return (a + a.conj().T) / 2
        self.base = np.linalg.qr(sample(6, 3))[0] @ np.diag([1., .91, 1.15])
        self.shapes = .14 * np.array([sample(6, 3), sample(6, 3)])
        self.hopping = .24 * np.array([hermitian(3), hermitian(3)])
        self.interaction = np.array([.6*hermitian(18), .25*hermitian(18), .25*hermitian(18)])
        self.relative = np.array([[.13, .17, 0], [.31, -.14, 0]])
        self.center = np.array([.12, .08, 0.])

    def orbital(self, point, derivatives=False):
        p = 2*np.pi*point[:2]
        u = self.base + np.einsum("i,imn->mn", np.exp(1j*p), self.shapes)
        h = np.diag([-1.6, .75, 1.9]) + np.einsum("i,imn->mn", np.sin(p), self.hopping)
        s = u.conj().T @ u
        energies, c = eigh(h, s)
        if not derivatives:
            return energies, c, u @ c
        du = (2j*np.pi*np.exp(1j*p))[:, None, None] * self.shapes
        b = u.conj().T @ du
        j = du.conj().transpose(0, 2, 1)[:, None] @ du[None, :]
        ao = AOGeometry(s, b + b.conj().transpose(0, 2, 1), b, j)
        dh = (2*np.pi*np.cos(p))[:, None, None] * self.hopping
        return energies, c, dh, ao

    def kernel(self, q, *, derivatives=True):
        angles = 2*np.pi*q[:2]
        w = self.interaction[0] + np.einsum("i,imn->mn", np.sin(angles), self.interaction[1:])
        dw = (2*np.pi*np.cos(angles))[:, None, None] * self.interaction[1:] if derivatives else None
        return w, dw

    def analytic(self, eta=1., *, solver="sum"):
        def window(point, bands, speed):
            if speed:
                return differentiate_bands(*self.orbital(point, True), bands)
            e, c, _ = self.orbital(point)
            return BandWindow(e[bands], c[:, bands])

        blocks = []
        for k in self.relative:
            val = window(k + (eta-1)*self.center, [0], eta-1)
            con = window(k + eta*self.center, [1, 2], eta)
            blocks.append(TransitionWindow(val, con))
        a, da = assemble_tda_response(blocks, *self.kernel(self.center), eta=eta)
        return analyze_analytic_exciton_qgt(a, da, blocks, eta=eta, solver=solver)

    def finite(self, h, eta=1.):
        points, waves, sectors = {}, [], {}
        def orbital_at(point):
            key = tuple(point)
            if key not in points:
                points[key] = len(waves)
                waves.append(self.orbital(point))
            return waves[points[key]]

        offsets = {0: np.zeros(3)}
        for i in range(2):
            for sign in (-1, 1):
                offsets[sign*(i+1)] = sign*h*np.eye(3)[i]
        for node, delta in offsets.items():
            q = self.center + delta
            factors, gaps, legs = [], [], []
            for k in self.relative:
                ph = k + (eta-1)*q
                pe = k + eta*q
                ev, v, _ = orbital_at(ph)
                ec, c, _ = orbital_at(pe)
                factors.append(np.kron(v[:, :1].conj(), c[:, 1:]))
                gaps.extend(ec[1:] - ev[0])
                legs.append((ph, pe))
            f = block_diag(*factors)
            w, _ = self.kernel(q, derivatives=False)
            _, x = np.linalg.eigh(np.diag(gaps) + f.conj().T @ w @ f)
            xb = x[:, 0].reshape(len(legs), 1, 2, 1)
            sectors[node] = [TransitionBlock(0, ph, pe, range(1), range(1, 3), amp)
                             for (ph, pe), amp in zip(legs, xb)]

        # Only form links needed by the axial/diagonal stencil.
        matrices = {}
        for a, ablocks in sectors.items():
            for b, bblocks in sectors.items():
                if a == b or a == -b or b == 0 or (a and abs(a) < abs(b)):
                    continue
                for x, y in zip(ablocks, bblocks):
                    for left, right in ((x.hole, y.hole), (x.electron, y.electron)):
                        i, j = points[tuple(left)], points[tuple(right)]
                        if i != j:
                            matrices[i,j,0,0,0] = waves[i][2].conj().T @ waves[j][2]
        links = BandLinks(np.array(list(points)), range(3), matrices)
        def overlap(a, b):
            return exciton_overlap(sectors[a], sectors[b], [links])
        return finite_difference_qgt(overlap, [h, h])


class AbacusH2:
    """Fixed three-hole quadrature at Qx=0.2. Native NSCF data and spin-adapted RPA AO kernels."""

    def __init__(self, directory):
        with np.load(directory / "h2_response.npz", allow_pickle=False) as archive:
            self.data = dict(archive)
        self.links = read_mmn(directory / "h2.mmn", kpoints_fractional=self.data["kpoints"],
                              band_indices=range(2))
        self.hr = read_csr(directory / "hrs1_nao.csr")
        self.sr = read_csr(directory / "sr_nao.csr")

    def analytic(self):
        z = self.data
        lattice = z["lattice"]  # Bohr, direct lattice rows
        direction = (2*np.pi * np.linalg.inv(lattice).T)[:1]  # d/d fractional Qx
        blocks = []
        for i, (iv, ic) in enumerate(zip(z["hole_indices"], z["electrons"][0])):
            p = z["kpoints"][ic]
            ds = bloch_gradient(self.sr, p, lattice, direction)
            dh = bloch_gradient(self.hr, p, lattice, direction)
            ao = AOGeometry(self.sr.to_k(p), ds, z["connection"][i,None],
                            z["derivative_gram"][i,None,None])
            c = differentiate_bands(z["e"][ic], z["c"][ic], dh, ao, [1], atol=2e-6)
            v = BandWindow(z["e"][iv,:1], z["c"][iv,:,:1])
            blocks.append(TransitionWindow(v, c))
        a, da = assemble_tda_response(blocks, z["kernel"][0], z["kernel_gradient"])
        return analyze_analytic_exciton_qgt(a, da, blocks)

    def sector(self, index):
        z = self.data
        factors, gaps = [], []
        for iv, ic in zip(z["hole_indices"], z["electrons"][index]):
            factors.append(np.kron(z["c"][iv,:,0].conj(), z["c"][ic,:,1])[:,None])
            gaps.append(z["e"][ic,1] - z["e"][iv,0])
        f = block_diag(*factors)
        a = np.diag(gaps) + f.conj().T @ z["kernel"][index] @ f
        energies, x = np.linalg.eigh(a)
        blocks = [TransitionBlock(0, k, k+[z["q"][index],0,0], range(1), range(1,2),
                                  x[i,:1].reshape(1,1,1)) for i,k in enumerate(z["holes"])]
        return energies, blocks

    def finite(self, index):
        # The .mmn mesh includes the fixed holes and each unfolded electron endpoint.
        z = self.data
        nodes = {a: self.sector(i)[1] for a,i in ((0,0), (-1,2*index+1), (1,2*index+2))}
        def overlap(a, b):
            return exciton_overlap(nodes[a], nodes[b], [self.links])
        return finite_difference_qgt(overlap, [z["steps"][index]])


def timed(call, repeats):
    result = call()  # warm-up
    times = []
    for _ in range(repeats):
        start = perf_counter()
        result = call()
        times.append(perf_counter() - start)
    return result, 1000*median(times)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", type=int, default=11)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    directory = Path(__file__).resolve().parents[1] / "tests/fixtures/qgt_h2/response"
    h2 = AbacusH2(directory)
    ref, ms = timed(h2.analytic, args.repeat)
    print(f"H2 RPA g_xx = {ref.tensor.item().real:.8f}, analytic {ms:.3f} ms")
    for i, h in enumerate(h2.data["steps"]):
        fd, elapsed = timed(lambda: h2.finite(i), args.repeat)
        print(f"h={h:.3f}  g_xx={fd.tensor.item().real:.8f}  FD {elapsed:.3f} ms")
    model = Model()
    print("Two-dimensional model")
    print("eta   analytic_ms     h         FD_ms      max_abs_error")
    for eta in (1., .5, 0.):
        ref, ms = timed(lambda: model.analytic(eta), args.repeat)
        for step in (.01, .005, .0025, .00125):
            fd, elapsed = timed(lambda: model.finite(step, eta), args.repeat)
            print(f"{eta:.1f}   {ms:10.3f}   {step:.5f}   {elapsed:8.3f}   "
                  f"{np.max(abs(fd.tensor-ref.tensor)):.9g}")
