#!/usr/bin/env python3
"""Independent 4x4 PBC J1-J2 Hamiltonian reference in the complete Sz=0 sector.

This diagonalizes H, not the D=8 PEPS. It does not evaluate or validate the
truncated-TRG variational energy.
"""
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

n, N, j2 = 4, 16, 0.5
masks = np.array(sorted(sum(1 << i for i in occupied)
                       for occupied in itertools.combinations(range(N), N // 2)), dtype=np.int64)
lookup = np.full(1 << N, -1, dtype=np.int64)
lookup[masks] = np.arange(len(masks))
bonds = []
for j in range(n):
    for i in range(n):
        a = i + n * j
        for di, dj, coupling in ((0, 1, 1.0), (1, 0, 1.0), (1, 1, j2), (1, -1, j2)):
            b = (i + di) % n + n * ((j + dj) % n)
            bonds.append((a, b, coupling))
assert len(bonds) == 64 and len({tuple(sorted((a, b))) for a, b, _ in bonds}) == 64
diagonal = np.zeros(len(masks))
row, col, values = [], [], []
for a, b, coupling in bonds:
    opposite = ((masks >> a) & 1) != ((masks >> b) & 1)
    diagonal += coupling * np.where(opposite, -0.25, 0.25)
    selected = np.flatnonzero(opposite)
    target = lookup[masks[opposite] ^ ((1 << a) | (1 << b))]
    assert np.all(target >= 0)
    row.extend(selected.tolist())
    col.extend(target.tolist())
    values.extend([0.5 * coupling] * len(selected))
row.extend(range(len(masks)))
col.extend(range(len(masks)))
values.extend(diagonal.tolist())
H = coo_matrix((values, (row, col)), shape=(len(masks), len(masks))).tocsr()
antisymmetric = H - H.T
hermiticity = float(np.max(np.abs(antisymmetric.data))) if antisymmetric.nnz else 0.0
ferromagnetic_energy = sum(c for _, _, c in bonds) / 4
uniform_error = float(np.max(np.abs(H @ np.ones(len(masks)) - ferromagnetic_energy)))
trace_expected = -len(masks) * sum(c for _, _, c in bonds) / (4 * (N - 1))
assert hermiticity == 0 and uniform_error < 1e-12
assert abs(H.diagonal().sum() - trace_expected) < 1e-10
v0 = np.random.default_rng(1731).normal(size=len(masks))
energies, vectors = eigsh(H, k=2, which="SA", tol=1e-12, v0=v0)
order = np.argsort(energies)
energies, vectors = energies[order], vectors[:, order]
residuals = [float(np.linalg.norm(H @ vectors[:, i] - energies[i] * vectors[:, i])) for i in range(2)]
assert max(residuals) < 1e-9
result = dict(physical_lattice=[n, n], J1=1.0, J2=j2, sector="Sz=0", sector_dimension=len(masks),
              total_energies=energies.tolist(), energies_per_site=(energies / N).tolist(),
              eigenpair_residual_norms=residuals, hermiticity_error=hermiticity,
              uniform_spin_multiplet_check_error=uniform_error,
              mean_diagonal=float(H.diagonal().mean()),
              note="Exact diagonalization reference in Sz=0; not exact contraction of the D8 PEPS")
path = Path(__file__).resolve().parents[1] / "docs" / "d8-validation" / "exact_hamiltonian_reference.json"
path.parent.mkdir(parents=True, exist_ok=True)
path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(result, indent=2))
