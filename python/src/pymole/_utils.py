"""
SPDX-License-Identifier: GPL-3.0-or-later
© 2008-2024 San Diego State University Research Foundation (SDSURF).
See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse

from .gradient import Gradient
from .grid import Grid


def extract_grid_axes(grid: Grid) -> tuple[tuple[int, ...], tuple[float, ...]]:
    """Extract ``(num_cells, spacings)`` in logical ``(x[, y[, z]])`` axis order.

    Supports both ``indexing='xy'`` (NumPy meshgrid default used by
    ``Grid.generate``) and ``indexing='ij'`` layouts for 1D, 2D, and 3D grids,
    ensuring ``m`` is always paired with ``dx``, ``n`` with ``dy``, and ``o``
    with ``dz``.
    """
    ndim = grid.ndim
    if ndim not in (1, 2, 3):
        raise ValueError(f"Unsupported grid dimension: {ndim}")

    if ndim == 1:
        x = np.asarray(grid.x, dtype=float)
        if x.ndim != 1 or x.size < 2:
            raise ValueError("1D grid must contain at least 2 points.")
        m = x.size - 1
        dx = float(x[1] - x[0])
        _validate_positive_spacings((dx,))
        return (m,), (dx,)

    if ndim == 2:
        x = np.asarray(grid.x, dtype=float)
        y = np.asarray(grid.y, dtype=float)
        if x.ndim != 2 or y.shape != x.shape or min(x.shape) < 2:
            raise ValueError(
                "2D grid arrays must share a 2D shape with at least 2 points per axis."
            )
        dx_xy = float(x[0, 1] - x[0, 0])
        dx_ij = float(x[1, 0] - x[0, 0])
        if abs(dx_xy) >= abs(dx_ij):
            # 'xy' indexing: array shape is (ny + 1, nx + 1)
            m = x.shape[1] - 1
            n = x.shape[0] - 1
            dx = dx_xy
            dy = float(y[1, 0] - y[0, 0])
        else:
            # 'ij' indexing: array shape is (nx + 1, ny + 1)
            m = x.shape[0] - 1
            n = x.shape[1] - 1
            dx = dx_ij
            dy = float(y[0, 1] - y[0, 0])
        _validate_positive_spacings((dx, dy))
        return (m, n), (dx, dy)

    x = np.asarray(grid.x, dtype=float)
    y = np.asarray(grid.y, dtype=float)
    z = np.asarray(grid.z, dtype=float)
    if x.ndim != 3 or y.shape != x.shape or z.shape != x.shape or min(x.shape) < 2:
        raise ValueError(
            "3D grid arrays must share a 3D shape with at least 2 points per axis."
        )
    dx_xy = float(x[0, 1, 0] - x[0, 0, 0])
    dx_ij = float(x[1, 0, 0] - x[0, 0, 0])
    if abs(dx_xy) >= abs(dx_ij):
        # 'xy' indexing: array shape is (ny + 1, nx + 1, nz + 1)
        m = x.shape[1] - 1
        n = x.shape[0] - 1
        o = x.shape[2] - 1
        dx = dx_xy
        dy = float(y[1, 0, 0] - y[0, 0, 0])
        dz = float(z[0, 0, 1] - z[0, 0, 0])
    else:
        # 'ij' indexing: array shape is (nx + 1, ny + 1, nz + 1)
        m = x.shape[0] - 1
        n = x.shape[1] - 1
        o = x.shape[2] - 1
        dx = dx_ij
        dy = float(y[0, 1, 0] - y[0, 0, 0])
        dz = float(z[0, 0, 1] - z[0, 0, 0])
    _validate_positive_spacings((dx, dy, dz))
    return (m, n, o), (dx, dy, dz)


def _validate_positive_spacings(spacings: tuple[float, ...]) -> None:
    for axis, step in enumerate(spacings):
        if not np.isfinite(step) or step <= 0.0:
            raise ValueError(
                f"Grid spacing along axis {axis} must be finite and strictly "
                f"positive, got {step}."
            )


def build_1d_mimetic_gradient(
    num_cells: int, dx: float, accuracy_order: int
) -> sparse.csr_matrix:
    """Build the 1D non-periodic mimetic gradient matrix of shape ``(m + 1, m + 2)``."""
    if accuracy_order not in (2, 4, 6):
        raise ValueError(f"Unsupported order of accuracy: {accuracy_order}")
    _validate_positive_spacings((dx,))
    min_cells = 2 * accuracy_order
    if num_cells < min_cells:
        raise ValueError(
            f"Number of cells ({num_cells}) must be at least {min_cells} "
            f"for accuracy order {accuracy_order}."
        )
    grid_1d = Grid(np.arange(num_cells + 1, dtype=float) * dx)
    return Gradient(grid_1d, accuracy_order).matrix
