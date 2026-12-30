"""
SPDX-License-Identifier: GPL-3.0-or-later
© 2008-2024 San Diego State University Research Foundation (SDSURF).
See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
"""

from __future__ import annotations

from abc import ABC, abstractmethod

from scipy import sparse

from ._utils import build_1d_mimetic_gradient, extract_grid_axes


class BoundaryCondition(ABC):
    """Base class for 1D, 2D, and 3D mimetic boundary condition operators."""

    @abstractmethod
    def apply(self) -> sparse.csr_matrix:
        """Subclasses must implement this."""
        raise NotImplementedError

    def isImplemented(self) -> bool:
        """Returns True if the boundary condition is implemented."""
        return self.apply != BoundaryCondition.apply

    @classmethod
    def hasImplemented(cls, bc) -> bool:
        """Returns True if the boundary condition is implemented."""
        return bc.apply != BoundaryCondition.apply

    def __init__(self, grid, accuracy_order: int = 2) -> None:
        self.grid = grid
        self.accuracy_order = accuracy_order

        if self.grid.ndim not in (1, 2, 3):
            raise ValueError(
                f"BoundaryCondition currently supports 1D, 2D, and 3D grids. "
                f"Got ndim={self.grid.ndim}"
            )
        if self.accuracy_order not in (2, 4, 6):
            raise ValueError(f"Unsupported order of accuracy: {self.accuracy_order}")

        self._configure_dimensions()
        self._matrix: sparse.csr_matrix | None = None

    def _configure_dimensions(self) -> None:
        cells, spacings = extract_grid_axes(self.grid)
        self._spacings = spacings
        if self.grid.ndim == 1:
            self.m = cells[0]
            self.n = None
            self.o = None
        elif self.grid.ndim == 2:
            self.m, self.n = cells
            self.o = None
        else:
            self.m, self.n, self.o = cells

    @property
    def matrix(self) -> sparse.csr_matrix:
        if self._matrix is None:
            self._matrix = self.apply()
        return self._matrix

    def _spacing_for_dimension(self, axis: int) -> float:
        return self._spacings[axis]

    def _build_1d_robin_matrix(
        self, size: int, dx: float, a: float, b: float
    ) -> sparse.csr_matrix:
        A = sparse.lil_matrix((size + 2, size + 2), dtype=float)
        A[0, 0] = a
        A[-1, -1] = a

        B = sparse.lil_matrix((size + 2, size + 1), dtype=float)
        B[0, 0] = -b
        B[-1, -1] = b

        G = build_1d_mimetic_gradient(size, dx, self.accuracy_order)
        return (A + B @ G).tocsr()
