"""
SPDX-License-Identifier: GPL-3.0-or-later
© 2008-2024 San Diego State University Research Foundation (SDSURF).
See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse

from .boundary_condition import BoundaryCondition


def _validate_scalar_coeff(name: str, value: float) -> float:
    if isinstance(value, bool):
        raise TypeError(f"{name} must be numeric, not bool.")
    val = float(value)
    if not np.isfinite(val):
        raise ValueError(f"{name} must be finite, got {value}.")
    return val


class RobinBoundaryCondition(BoundaryCondition):
    """Mimetic Robin boundary condition ``a * u + b * du/dn`` in 1D, 2D, and 3D."""

    def __init__(
        self,
        grid,
        accuracy_order: int = 2,
        dirichlet_coefficient: float = 1.0,
        neumann_coefficient: float = 1.0,
    ) -> None:
        self.dirichlet_coefficient = _validate_scalar_coeff(
            "dirichlet_coefficient", dirichlet_coefficient
        )
        self.neumann_coefficient = _validate_scalar_coeff(
            "neumann_coefficient", neumann_coefficient
        )
        super().__init__(grid, accuracy_order)

    def apply(self) -> sparse.csr_matrix:
        if self.grid.ndim == 1:
            return self._build_1d_robin_matrix(
                self.m,
                self._spacing_for_dimension(0),
                self.dirichlet_coefficient,
                self.neumann_coefficient,
            )

        if self.grid.ndim == 2:
            Bm = self._build_1d_robin_matrix(
                self.m,
                self._spacing_for_dimension(0),
                self.dirichlet_coefficient,
                self.neumann_coefficient,
            )
            Bn = self._build_1d_robin_matrix(
                self.n,
                self._spacing_for_dimension(1),
                self.dirichlet_coefficient,
                self.neumann_coefficient,
            )

            Im = sparse.eye(self.m + 2, format="csr")
            In = sparse.eye(self.n + 2, format="lil")
            In[0, 0] = 0.0
            In[-1, -1] = 0.0
            In = In.tocsr()

            BC1 = sparse.kron(In, Bm, format="csr")
            BC2 = sparse.kron(Bn, Im, format="csr")
            return (BC1 + BC2).tocsr()

        if self.grid.ndim == 3:
            Bm = self._build_1d_robin_matrix(
                self.m,
                self._spacing_for_dimension(0),
                self.dirichlet_coefficient,
                self.neumann_coefficient,
            )
            Bn = self._build_1d_robin_matrix(
                self.n,
                self._spacing_for_dimension(1),
                self.dirichlet_coefficient,
                self.neumann_coefficient,
            )
            Bo = self._build_1d_robin_matrix(
                self.o,
                self._spacing_for_dimension(2),
                self.dirichlet_coefficient,
                self.neumann_coefficient,
            )

            Im = sparse.eye(self.m + 2, format="csr")
            In = sparse.eye(self.n + 2, format="csr")
            Io = sparse.eye(self.o + 2, format="lil")
            Io[0, 0] = 0.0
            Io[-1, -1] = 0.0
            Io = Io.tocsr()

            In2 = In.tolil()
            In2[0, 0] = 0.0
            In2[-1, -1] = 0.0
            In2 = In2.tocsr()

            BC1 = sparse.kron(sparse.kron(Io, In2, format="csr"), Bm, format="csr")
            BC2 = sparse.kron(sparse.kron(Io, Bn, format="csr"), Im, format="csr")
            BC3 = sparse.kron(sparse.kron(Bo, In, format="csr"), Im, format="csr")
            return (BC1 + BC2 + BC3).tocsr()

        raise ValueError(f"Unsupported grid dimension: {self.grid.ndim}")
