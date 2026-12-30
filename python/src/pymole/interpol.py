"""
SPDX-License-Identifier: GPL-3.0-or-later
© 2008-2024 San Diego State University Research Foundation (SDSURF).
See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy import sparse

from ._utils import extract_grid_axes

_VALID_HIGH_ORDERS = (2, 4, 6, 8)


def _normalize_weights(c: float | Sequence[float], ndim: int) -> tuple[float, ...]:
    if isinstance(c, bool):
        raise TypeError("Interpolation weight c must be numeric, not bool.")
    if isinstance(c, (int, float, np.number)):
        weights = tuple(float(c) for _ in range(ndim))
    else:
        arr = np.asarray(c, dtype=float)
        if arr.ndim != 1 or arr.size != ndim:
            raise ValueError(
                f"Expected scalar or {ndim}-element sequence for c, "
                f"got shape {arr.shape}."
            )
        weights = tuple(float(v) for v in arr)

    for axis, w in enumerate(weights):
        if not np.isfinite(w) or not (0.0 <= w <= 1.0):
            raise ValueError(
                f"Interpolation weight c[{axis}] must satisfy 0.0 <= c <= 1.0, got {w}."
            )
    return weights


def _resolve_axis_periodicity(
    ndim: int,
    dc: Sequence[float] | None,
    nc: Sequence[float] | None,
    periodic: bool | Sequence[bool] | None,
) -> tuple[bool, ...]:
    if periodic is not None and (dc is not None or nc is not None):
        raise ValueError("Specify either 'periodic' or ('dc', 'nc'), not both.")
    if (dc is None) != (nc is None):
        raise ValueError("Both 'dc' and 'nc' must be provided together.")

    if periodic is not None:
        if isinstance(periodic, (bool, np.bool_)):
            return tuple(bool(periodic) for _ in range(ndim))
        flags = tuple(bool(p) for p in periodic)
        if len(flags) != ndim:
            raise ValueError(
                f"Expected scalar bool or {ndim}-element sequence for periodic, "
                f"got length {len(flags)}."
            )
        return flags

    if dc is None and nc is None:
        return tuple(False for _ in range(ndim))

    dc_arr = np.asarray(dc, dtype=float)
    nc_arr = np.asarray(nc, dtype=float)
    expected = 2 * ndim
    if dc_arr.ndim != 1 or dc_arr.size != expected:
        raise ValueError(
            f"Expected 'dc' to be a 1D sequence of length {expected}, "
            f"got shape {dc_arr.shape}."
        )
    if nc_arr.ndim != 1 or nc_arr.size != expected:
        raise ValueError(
            f"Expected 'nc' to be a 1D sequence of length {expected}, "
            f"got shape {nc_arr.shape}."
        )

    flags_list: list[bool] = []
    for axis in range(ndim):
        i0, i1 = 2 * axis, 2 * axis + 1
        is_per = bool(
            dc_arr[i0] == 0.0
            and dc_arr[i1] == 0.0
            and nc_arr[i0] == 0.0
            and nc_arr[i1] == 0.0
        )
        flags_list.append(is_per)
    return tuple(flags_list)


def _trim_identity(m: int) -> sparse.csr_matrix:
    """Return ``m x (m + 2)`` matrix extracting interior cell centers."""
    return sparse.eye(m + 2, format="csr")[1:-1, :]


def _pad_identity(m: int) -> sparse.csr_matrix:
    """Return ``(m + 2) x m`` matrix embedding interior cell centers."""
    return sparse.eye(m + 2, format="csr")[:, 1:-1]


def _validate_high_order(accuracy_order: int, cells: tuple[int, ...]) -> None:
    if accuracy_order not in _VALID_HIGH_ORDERS:
        raise ValueError(
            f"Unsupported order of accuracy: {accuracy_order}. "
            f"Expected one of {_VALID_HIGH_ORDERS}."
        )
    min_cells = 2 * accuracy_order + 1
    for axis, m in enumerate(cells):
        if m < min_cells:
            raise ValueError(
                f"Axis {axis} has {m} cells, but at least {min_cells} cells are "
                f"required for accuracy order {accuracy_order}."
            )


def _periodic_stencil_vector(accuracy_order: int, m: int) -> np.ndarray:
    """Return the first-column periodic stencil vector ``V`` of length ``m``."""
    v = np.zeros(m, dtype=float)
    if accuracy_order == 2:
        v[0] = 1.0 / 2.0
        v[1] = 1.0 / 2.0
    elif accuracy_order == 4:
        v[0] = 72.0 / 128.0
        v[1] = 72.0 / 128.0
        v[2] = -8.0 / 128.0
        v[m - 1] = -8.0 / 128.0
    elif accuracy_order == 6:
        v[0] = 600.0 / 1024.0
        v[1] = 600.0 / 1024.0
        v[2] = -100.0 / 1024.0
        v[3] = 12.0 / 1024.0
        v[m - 2] = 12.0 / 1024.0
        v[m - 1] = -100.0 / 1024.0
    elif accuracy_order == 8:
        v[0] = 1225.0 / 2048.0
        v[1] = 1225.0 / 2048.0
        v[2] = -245.0 / 2048.0
        v[3] = 49.0 / 2048.0
        v[4] = -5.0 / 2048.0
        v[m - 3] = -5.0 / 2048.0
        v[m - 2] = 49.0 / 2048.0
        v[m - 1] = -245.0 / 2048.0
    else:
        raise ValueError(f"Unsupported order of accuracy: {accuracy_order}")
    return v


def _build_1d_periodic_circulant(
    accuracy_order: int, m: int, transpose: bool
) -> sparse.csr_matrix:
    """Build ``m x m`` periodic interpolator.

    ``transpose=False`` gives ``A[i, j] = V[(i - j) % m]`` (CtoF / CtoN).
    ``transpose=True`` gives ``A[i, j] = V[(j - i) % m]`` (FtoC / NtoC).
    """
    v = _periodic_stencil_vector(accuracy_order, m)
    nz_offsets = np.flatnonzero(v)
    rows: list[np.ndarray] = []
    cols: list[np.ndarray] = []
    data: list[np.ndarray] = []
    idx = np.arange(m, dtype=int)
    for offset in nz_offsets:
        val = float(v[offset])
        if transpose:
            # (j - i) % m == offset -> j = (i + offset) % m
            c = (idx + offset) % m
        else:
            # (i - j) % m == offset -> j = (i - offset) % m
            c = (idx - offset) % m
        rows.append(idx)
        cols.append(c)
        data.append(np.full(m, val, dtype=float))
    return sparse.coo_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(m, m),
        dtype=float,
    ).tocsr()


def _build_1d_c_to_f_nonperiodic(accuracy_order: int, m: int) -> sparse.csr_matrix:
    """Build 1D non-periodic centers-to-faces/nodes matrix ``(m + 1, m + 2)``."""
    mat = sparse.lil_matrix((m + 1, m + 2), dtype=float)

    if accuracy_order == 2:
        mat[0, 0] = 1.0
        mat[m, m + 1] = 1.0
        for i in range(1, m):
            mat[i, i] = 0.5
            mat[i, i + 1] = 0.5
        return mat.tocsr()

    if accuracy_order == 4:
        mat[0, 0] = 112.0
        mat[m, m + 1] = 112.0
        a = np.array([-16.0, 70.0, 70.0, -14.0, 2.0])
        mat[1, 0:5] = a
        mat[m - 1, m - 3 : m + 2] = a[::-1]
        interior = np.array([-7.0, 63.0, 63.0, -7.0])
        for i in range(2, m - 1):
            mat[i, i - 1 : i + 3] = interior
        return (mat / 112.0).tocsr()

    if accuracy_order == 6:
        mat[0, 0] = 8448.0
        mat[m, m + 1] = 8448.0
        a = np.array(
            [
                [-768.0, 4158.0, 6930.0, -2772.0, 1188.0, -330.0, 42.0],
                [256.0, -924.0, 4620.0, 5544.0, -1320.0, 308.0, -36.0],
            ]
        )
        mat[1:3, 0:7] = a
        mat[m - 2 : m, m - 5 : m + 2] = np.rot90(a, 2)
        interior = np.array([99.0, -825.0, 4950.0, 4950.0, -825.0, 99.0])
        for i in range(3, m - 2):
            mat[i, i - 2 : i + 4] = interior
        return (mat / 8448.0).tocsr()

    if accuracy_order == 8:
        mat[0, 0] = 1.0
        mat[m, m + 1] = 1.0
        a = np.array(
            [
                [
                    -1.0 / 15.0,
                    429.0 / 1024.0,
                    1001.0 / 1024.0,
                    -3003.0 / 5120.0,
                    429.0 / 1024.0,
                    -715.0 / 3072.0,
                    91.0 / 1024.0,
                    -21.0 / 1024.0,
                    11.0 / 5120.0,
                ],
                [
                    1.0 / 65.0,
                    -33.0 / 512.0,
                    231.0 / 512.0,
                    2079.0 / 2560.0,
                    -165.0 / 512.0,
                    77.0 / 512.0,
                    -27.0 / 512.0,
                    77.0 / 6656.0,
                    -3.0 / 2560.0,
                ],
                [
                    -1.0 / 143.0,
                    27.0 / 1024.0,
                    -105.0 / 1024.0,
                    567.0 / 1024.0,
                    675.0 / 1024.0,
                    -175.0 / 1024.0,
                    567.0 / 11264.0,
                    -135.0 / 13312.0,
                    1.0 / 1024.0,
                ],
            ]
        )
        mat[1:4, 0:9] = a
        mat[m - 3 : m, m - 7 : m + 2] = np.rot90(a, 2)
        interior = np.array(
            [
                -5.0 / 2048.0,
                49.0 / 2048.0,
                -245.0 / 2048.0,
                1225.0 / 2048.0,
                1225.0 / 2048.0,
                -245.0 / 2048.0,
                49.0 / 2048.0,
                -5.0 / 2048.0,
            ]
        )
        for i in range(4, m - 3):
            mat[i, i - 3 : i + 5] = interior
        return mat.tocsr()

    raise ValueError(f"Unsupported order of accuracy: {accuracy_order}")


def _build_1d_f_to_c_nonperiodic(accuracy_order: int, m: int) -> sparse.csr_matrix:
    """Build 1D non-periodic faces/nodes-to-centers matrix ``(m + 2, m + 1)``."""
    mat = sparse.lil_matrix((m + 2, m + 1), dtype=float)

    if accuracy_order == 2:
        mat[0, 0] = 1.0
        mat[m + 1, m] = 1.0
        for i in range(1, m + 1):
            mat[i, i - 1] = 0.5
            mat[i, i] = 0.5
        return mat.tocsr()

    if accuracy_order == 4:
        mat[0, 0] = 128.0
        mat[m + 1, m] = 128.0
        a = np.array([35.0, 140.0, -70.0, 28.0, -5.0])
        mat[1, 0:5] = a
        mat[m, m - 4 : m + 1] = a[::-1]
        interior = np.array([-8.0, 72.0, 72.0, -8.0])
        for i in range(2, m):
            mat[i, i - 2 : i + 2] = interior
        return (mat / 128.0).tocsr()

    if accuracy_order == 6:
        mat[0, 0] = 1024.0
        mat[m + 1, m] = 1024.0
        a = np.array(
            [
                [231.0, 1386.0, -1155.0, 924.0, -495.0, 154.0, -21.0],
                [-21.0, 378.0, 945.0, -420.0, 189.0, -54.0, 7.0],
            ]
        )
        mat[1:3, 0:7] = a
        mat[m - 1 : m + 1, m - 6 : m + 1] = np.rot90(a, 2)
        interior = np.array([12.0, -100.0, 600.0, 600.0, -100.0, 12.0])
        for i in range(3, m - 1):
            mat[i, i - 3 : i + 3] = interior
        return (mat / 1024.0).tocsr()

    if accuracy_order == 8:
        mat[0, 0] = 1.0
        mat[m + 1, m] = 1.0
        a = np.array(
            [
                [
                    6435.0 / 32768.0,
                    6435.0 / 4096.0,
                    -15015.0 / 8192.0,
                    9009.0 / 4096.0,
                    -32175.0 / 16384.0,
                    5005.0 / 4096.0,
                    -4095.0 / 8192.0,
                    495.0 / 4096.0,
                    -429.0 / 32768.0,
                ],
                [
                    -429.0 / 32768.0,
                    1287.0 / 4096.0,
                    9009.0 / 8192.0,
                    -3003.0 / 4096.0,
                    9009.0 / 16384.0,
                    -1287.0 / 4096.0,
                    1001.0 / 8192.0,
                    -117.0 / 4096.0,
                    99.0 / 32768.0,
                ],
                [
                    99.0 / 32768.0,
                    -165.0 / 4096.0,
                    3465.0 / 8192.0,
                    3465.0 / 4096.0,
                    -5775.0 / 16384.0,
                    693.0 / 4096.0,
                    -495.0 / 8192.0,
                    55.0 / 4096.0,
                    -45.0 / 32768.0,
                ],
            ]
        )
        mat[1:4, 0:9] = a
        mat[m - 2 : m + 1, m - 8 : m + 1] = np.rot90(a, 2)
        interior = np.array(
            [
                -5.0 / 2048.0,
                49.0 / 2048.0,
                -245.0 / 2048.0,
                1225.0 / 2048.0,
                1225.0 / 2048.0,
                -245.0 / 2048.0,
                49.0 / 2048.0,
                -5.0 / 2048.0,
            ]
        )
        for i in range(4, m - 2):
            mat[i, i - 4 : i + 4] = interior
        return mat.tocsr()

    raise ValueError(f"Unsupported order of accuracy: {accuracy_order}")


class Interpol:
    """Second-order staggered mimetic interpolator in 1D, 2D, and 3D.

    Matches MOLE's ``Interpol`` C++ class (``src/cpp/interpol.cpp``) and Octave
    ``interpol``/``interpol2D``/``interpol3D`` (``dual=False``, centers to
    faces) and ``interpolD``/``interpolD2D``/``interpolD3D`` (``dual=True``,
    faces to centers).
    """

    def __init__(
        self,
        grid,
        c: float | Sequence[float] = 0.5,
        dual: bool = False,
    ) -> None:
        self.grid = grid
        cells, _ = extract_grid_axes(grid)
        for axis, m in enumerate(cells):
            if m < 4:
                raise ValueError(
                    f"Axis {axis} has {m} cells; Interpol requires at least 4 "
                    "cells per axis."
                )
        self._cells = cells
        self.weights = _normalize_weights(c, grid.ndim)
        self.dual = bool(dual)
        self._matrix = self._construct_matrix()

    @property
    def matrix(self) -> sparse.csr_matrix:
        return self._matrix

    @staticmethod
    def _build_1d(m: int, c: float, dual: bool) -> sparse.csr_matrix:
        if not dual:
            mat = sparse.lil_matrix((m + 1, m + 2), dtype=float)
            mat[0, 0] = 1.0
            mat[m, m + 1] = 1.0
            for i in range(1, m):
                mat[i, i] = c
                mat[i, i + 1] = 1.0 - c
            return mat.tocsr()

        mat = sparse.lil_matrix((m + 2, m + 1), dtype=float)
        mat[0, 0] = 1.0
        mat[m + 1, m] = 1.0
        for i in range(1, m + 1):
            mat[i, i - 1] = c
            mat[i, i] = 1.0 - c
        return mat.tocsr()

    def _construct_matrix(self) -> sparse.csr_matrix:
        ndim = self.grid.ndim
        if ndim == 1:
            return self._build_1d(self._cells[0], self.weights[0], self.dual)

        if ndim == 2:
            m, n = self._cells
            c1, c2 = self.weights
            Ix = self._build_1d(m, c1, self.dual)
            Iy = self._build_1d(n, c2, self.dual)
            if not self.dual:
                Im = _trim_identity(m)
                In = _trim_identity(n)
                I1 = sparse.kron(In, Ix, format="csr")
                I2 = sparse.kron(Iy, Im, format="csr")
                return sparse.vstack([I1, I2], format="csr")

            Im = _pad_identity(m)
            In = _pad_identity(n)
            Sx = sparse.kron(In, Ix, format="csr")
            Sy = sparse.kron(Iy, Im, format="csr")
            return sparse.hstack([Sx, Sy], format="csr")

        m, n, o = self._cells
        c1, c2, c3 = self.weights
        Ix = self._build_1d(m, c1, self.dual)
        Iy = self._build_1d(n, c2, self.dual)
        Iz = self._build_1d(o, c3, self.dual)
        if not self.dual:
            Im = _trim_identity(m)
            In = _trim_identity(n)
            Io = _trim_identity(o)
            I1 = sparse.kron(sparse.kron(Io, In, format="csr"), Ix, format="csr")
            I2 = sparse.kron(sparse.kron(Io, Iy, format="csr"), Im, format="csr")
            I3 = sparse.kron(sparse.kron(Iz, In, format="csr"), Im, format="csr")
            return sparse.vstack([I1, I2, I3], format="csr")

        Im = _pad_identity(m)
        In = _pad_identity(n)
        Io = _pad_identity(o)
        Sx = sparse.kron(sparse.kron(Io, In, format="csr"), Ix, format="csr")
        Sy = sparse.kron(sparse.kron(Io, Iy, format="csr"), Im, format="csr")
        Sz = sparse.kron(sparse.kron(Iz, In, format="csr"), Im, format="csr")
        return sparse.hstack([Sx, Sy, Sz], format="csr")


class _HighOrderInterpolBase:
    """Shared base for high-order (k = 2, 4, 6, 8) mimetic interpolators."""

    def __init__(
        self,
        grid,
        accuracy_order: int = 2,
        dc: Sequence[float] | None = None,
        nc: Sequence[float] | None = None,
        periodic: bool | Sequence[bool] | None = None,
    ) -> None:
        self.grid = grid
        self.accuracy_order = accuracy_order
        cells, _ = extract_grid_axes(grid)
        _validate_high_order(accuracy_order, cells)
        self._cells = cells
        self.periodic = _resolve_axis_periodicity(grid.ndim, dc, nc, periodic)
        self._matrix = self._construct_matrix()

    @classmethod
    def minimum_cells_for_order(cls, accuracy_order: int) -> int:
        if accuracy_order not in _VALID_HIGH_ORDERS:
            raise ValueError(
                f"Unsupported order of accuracy: {accuracy_order}. "
                f"Expected one of {_VALID_HIGH_ORDERS}."
            )
        return 2 * accuracy_order + 1

    @property
    def matrix(self) -> sparse.csr_matrix:
        return self._matrix

    def _construct_matrix(self) -> sparse.csr_matrix:
        raise NotImplementedError


class InterpolCtoF(_HighOrderInterpolBase):
    """High-order (k = 2, 4, 6, 8) mimetic interpolator from cell centers to faces.

    Matches MOLE's ``InterpolCtoF`` C++ class (``src/cpp/interpolCtoF.cpp``) and
    Octave ``interpolCentersToFacesD{1D,2D,3D}``.
    """

    def _axis_pair(
        self, m: int, is_periodic: bool
    ) -> tuple[sparse.csr_matrix, sparse.csr_matrix]:
        if is_periodic:
            return (
                _build_1d_periodic_circulant(self.accuracy_order, m, transpose=False),
                sparse.eye(m, format="csr"),
            )
        return (
            _build_1d_c_to_f_nonperiodic(self.accuracy_order, m),
            _trim_identity(m),
        )

    def _construct_matrix(self) -> sparse.csr_matrix:
        ndim = self.grid.ndim
        if ndim == 1:
            Ix, _ = self._axis_pair(self._cells[0], self.periodic[0])
            return Ix

        if ndim == 2:
            Ix, Im = self._axis_pair(self._cells[0], self.periodic[0])
            Iy, In = self._axis_pair(self._cells[1], self.periodic[1])
            I1 = sparse.kron(In, Ix, format="csr")
            I2 = sparse.kron(Iy, Im, format="csr")
            return sparse.block_diag([I1, I2], format="csr")

        Ix, Im = self._axis_pair(self._cells[0], self.periodic[0])
        Iy, In = self._axis_pair(self._cells[1], self.periodic[1])
        Iz, Io = self._axis_pair(self._cells[2], self.periodic[2])
        I1 = sparse.kron(sparse.kron(Io, In, format="csr"), Ix, format="csr")
        I2 = sparse.kron(sparse.kron(Io, Iy, format="csr"), Im, format="csr")
        I3 = sparse.kron(sparse.kron(Iz, In, format="csr"), Im, format="csr")
        return sparse.block_diag([I1, I2, I3], format="csr")


class InterpolFtoC(_HighOrderInterpolBase):
    """High-order (k = 2, 4, 6, 8) mimetic interpolator from faces to cell centers.

    Matches MOLE's ``InterpolFtoC`` C++ class (``src/cpp/interpolFtoC.cpp``) and
    Octave ``interpolFacesToCentersG{1D,2D,3D}``.
    """

    def _axis_pair(
        self, m: int, is_periodic: bool
    ) -> tuple[sparse.csr_matrix, sparse.csr_matrix]:
        if is_periodic:
            return (
                _build_1d_periodic_circulant(self.accuracy_order, m, transpose=True),
                sparse.eye(m, format="csr"),
            )
        return (
            _build_1d_f_to_c_nonperiodic(self.accuracy_order, m),
            _pad_identity(m),
        )

    def _construct_matrix(self) -> sparse.csr_matrix:
        ndim = self.grid.ndim
        if ndim == 1:
            Ix, _ = self._axis_pair(self._cells[0], self.periodic[0])
            return Ix

        if ndim == 2:
            Ix, Im = self._axis_pair(self._cells[0], self.periodic[0])
            Iy, In = self._axis_pair(self._cells[1], self.periodic[1])
            I1 = sparse.kron(In, Ix, format="csr")
            I2 = sparse.kron(Iy, Im, format="csr")
            return sparse.block_diag([I1, I2], format="csr")

        Ix, Im = self._axis_pair(self._cells[0], self.periodic[0])
        Iy, In = self._axis_pair(self._cells[1], self.periodic[1])
        Iz, Io = self._axis_pair(self._cells[2], self.periodic[2])
        I1 = sparse.kron(sparse.kron(Io, In, format="csr"), Ix, format="csr")
        I2 = sparse.kron(sparse.kron(Io, Iy, format="csr"), Im, format="csr")
        I3 = sparse.kron(sparse.kron(Iz, In, format="csr"), Im, format="csr")
        return sparse.block_diag([I1, I2, I3], format="csr")


class InterpolCtoN(_HighOrderInterpolBase):
    """High-order (k = 2, 4, 6, 8) mimetic interpolator from cell centers to nodes.

    Matches MOLE's ``InterpolCtoN`` C++ class (``src/cpp/interpolCtoN.cpp``) and
    Octave ``interpolCentersToNodes{1D,2D,3D}``.
    """

    def _axis_matrix(self, m: int, is_periodic: bool) -> sparse.csr_matrix:
        if is_periodic:
            return _build_1d_periodic_circulant(self.accuracy_order, m, transpose=False)
        return _build_1d_c_to_f_nonperiodic(self.accuracy_order, m)

    def _construct_matrix(self) -> sparse.csr_matrix:
        ndim = self.grid.ndim
        if ndim == 1:
            return self._axis_matrix(self._cells[0], self.periodic[0])

        if ndim == 2:
            Ix = self._axis_matrix(self._cells[0], self.periodic[0])
            Iy = self._axis_matrix(self._cells[1], self.periodic[1])
            return sparse.kron(Iy, Ix, format="csr")

        Ix = self._axis_matrix(self._cells[0], self.periodic[0])
        Iy = self._axis_matrix(self._cells[1], self.periodic[1])
        Iz = self._axis_matrix(self._cells[2], self.periodic[2])
        return sparse.kron(Iz, sparse.kron(Iy, Ix, format="csr"), format="csr")


class InterpolNtoC(_HighOrderInterpolBase):
    """High-order (k = 2, 4, 6, 8) mimetic interpolator from nodes to cell centers.

    Matches MOLE's ``InterpolNtoC`` C++ class (``src/cpp/interpolNtoC.cpp``) and
    Octave ``interpolNodesToCenters{1D,2D,3D}``.
    """

    def _axis_matrix(self, m: int, is_periodic: bool) -> sparse.csr_matrix:
        if is_periodic:
            return _build_1d_periodic_circulant(self.accuracy_order, m, transpose=True)
        return _build_1d_f_to_c_nonperiodic(self.accuracy_order, m)

    def _construct_matrix(self) -> sparse.csr_matrix:
        ndim = self.grid.ndim
        if ndim == 1:
            return self._axis_matrix(self._cells[0], self.periodic[0])

        if ndim == 2:
            Ix = self._axis_matrix(self._cells[0], self.periodic[0])
            Iy = self._axis_matrix(self._cells[1], self.periodic[1])
            return sparse.kron(Iy, Ix, format="csr")

        Ix = self._axis_matrix(self._cells[0], self.periodic[0])
        Iy = self._axis_matrix(self._cells[1], self.periodic[1])
        Iz = self._axis_matrix(self._cells[2], self.periodic[2])
        return sparse.kron(Iz, sparse.kron(Iy, Ix, format="csr"), format="csr")
