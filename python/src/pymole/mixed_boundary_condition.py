"""
SPDX-License-Identifier: GPL-3.0-or-later
© 2008-2024 San Diego State University Research Foundation (SDSURF).
See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy import sparse

from ._utils import build_1d_mimetic_gradient
from .boundary_condition import BoundaryCondition

_VALID_BC_TYPES = ("Dirichlet", "Neumann", "Robin")


def _normalize_face_spec(
    face_name: str,
    bc_type: str | None,
    coeffs: float | Sequence[float] | None,
) -> tuple[str, tuple[float, ...]]:
    if bc_type not in _VALID_BC_TYPES:
        raise ValueError(
            f"Unknown boundary condition type for {face_name!r}: {bc_type!r}. "
            f"Expected one of {_VALID_BC_TYPES}."
        )
    if coeffs is None:
        raise ValueError(f"Missing coefficients for {face_name!r} boundary.")

    if isinstance(coeffs, bool):
        raise TypeError(f"Coefficients for {face_name!r} must be numeric, not bool.")
    if isinstance(coeffs, (int, float, np.number)):
        values = (float(coeffs),)
    else:
        arr = np.asarray(coeffs, dtype=float)
        if arr.ndim != 1:
            raise ValueError(
                f"Coefficients for {face_name!r} must be a scalar or 1D sequence."
            )
        values = tuple(float(v) for v in arr)

    expected_len = 2 if bc_type == "Robin" else 1
    if len(values) != expected_len:
        raise ValueError(
            f"{bc_type} boundary condition on {face_name!r} requires "
            f"{expected_len} coefficient(s), got {len(values)}."
        )
    if not all(np.isfinite(v) for v in values):
        raise ValueError(
            f"Coefficients for {face_name!r} must be finite numbers, got {values}."
        )
    return bc_type, values


class MixedBoundaryCondition(BoundaryCondition):
    """Mimetic mixed boundary condition operator in 1D, 2D, and 3D.

    Matches MOLE's ``MixedBC`` C++ class (``src/cpp/mixedbc.cpp``) and Octave
    ``mixedBC`` / ``mixedBC2D`` / ``mixedBC3D`` functions, allowing each
    boundary face to independently specify ``"Dirichlet"``, ``"Neumann"``, or
    ``"Robin"`` conditions:

    - 1D: ``left``, ``right``
    - 2D: ``left``, ``right``, ``bottom``, ``top``
    - 3D: ``left``, ``right``, ``bottom``, ``top``, ``front``, ``back``

    Coefficients follow MOLE's convention:

    - ``"Dirichlet"``: ``[a]`` (or scalar ``a``) imposing ``a * u``
    - ``"Neumann"``: ``[b]`` (or scalar ``b``) imposing ``b * du/dn``
      (outward normal: ``-b * du/dx`` on left/bottom/front, ``+b * du/dx`` on
      right/top/back)
    - ``"Robin"``: ``[a, b]`` imposing ``a * u + b * du/dn``
    """

    def __init__(
        self,
        grid,
        accuracy_order: int = 2,
        left: str = "Dirichlet",
        coeffs_left: float | Sequence[float] = (1.0,),
        right: str = "Dirichlet",
        coeffs_right: float | Sequence[float] = (1.0,),
        bottom: str | None = None,
        coeffs_bottom: float | Sequence[float] | None = None,
        top: str | None = None,
        coeffs_top: float | Sequence[float] | None = None,
        front: str | None = None,
        coeffs_front: float | Sequence[float] | None = None,
        back: str | None = None,
        coeffs_back: float | Sequence[float] | None = None,
    ) -> None:
        super().__init__(grid, accuracy_order)

        self.left, self.coeffs_left = _normalize_face_spec("left", left, coeffs_left)
        self.right, self.coeffs_right = _normalize_face_spec(
            "right", right, coeffs_right
        )

        if self.grid.ndim == 1:
            if any(
                arg is not None
                for arg in (
                    bottom,
                    coeffs_bottom,
                    top,
                    coeffs_top,
                    front,
                    coeffs_front,
                    back,
                    coeffs_back,
                )
            ):
                raise ValueError(
                    "1D MixedBoundaryCondition accepts only left/right boundary "
                    "specifications."
                )
            self.bottom = self.top = self.front = self.back = None
            self.coeffs_bottom = None
            self.coeffs_top = None
            self.coeffs_front = None
            self.coeffs_back = None
        elif self.grid.ndim == 2:
            if any(arg is not None for arg in (front, coeffs_front, back, coeffs_back)):
                raise ValueError(
                    "2D MixedBoundaryCondition does not accept front/back boundary "
                    "specifications."
                )
            self.bottom, self.coeffs_bottom = _normalize_face_spec(
                "bottom", bottom, coeffs_bottom
            )
            self.top, self.coeffs_top = _normalize_face_spec("top", top, coeffs_top)
            self.front = self.back = None
            self.coeffs_front = self.coeffs_back = None
        else:
            self.bottom, self.coeffs_bottom = _normalize_face_spec(
                "bottom", bottom, coeffs_bottom
            )
            self.top, self.coeffs_top = _normalize_face_spec("top", top, coeffs_top)
            self.front, self.coeffs_front = _normalize_face_spec(
                "front", front, coeffs_front
            )
            self.back, self.coeffs_back = _normalize_face_spec(
                "back", back, coeffs_back
            )

    def _build_1d_mixed_matrix(
        self,
        size: int,
        dx: float,
        low_type: str,
        low_coeffs: tuple[float, ...],
        high_type: str,
        high_coeffs: tuple[float, ...],
    ) -> sparse.csr_matrix:
        A = sparse.lil_matrix((size + 2, size + 2), dtype=float)
        B = sparse.lil_matrix((size + 2, size + 1), dtype=float)
        needs_gradient = False

        if low_type == "Dirichlet":
            A[0, 0] = low_coeffs[0]
        elif low_type == "Neumann":
            B[0, 0] = -low_coeffs[0]
            needs_gradient = True
        else:
            A[0, 0] = low_coeffs[0]
            B[0, 0] = -low_coeffs[1]
            needs_gradient = True

        if high_type == "Dirichlet":
            A[size + 1, size + 1] = high_coeffs[0]
        elif high_type == "Neumann":
            B[size + 1, size] = high_coeffs[0]
            needs_gradient = True
        else:
            A[size + 1, size + 1] = high_coeffs[0]
            B[size + 1, size] = high_coeffs[1]
            needs_gradient = True

        if needs_gradient:
            G = build_1d_mimetic_gradient(size, dx, self.accuracy_order)
            return (A + B @ G).tocsr()

        # Still validate minimum cell count for the requested accuracy order
        # even when both ends are pure Dirichlet.
        min_cells = 2 * self.accuracy_order
        if size < min_cells:
            raise ValueError(
                f"Number of cells ({size}) must be at least {min_cells} "
                f"for accuracy order {self.accuracy_order}."
            )
        return A.tocsr()

    def apply(self) -> sparse.csr_matrix:
        if self.grid.ndim == 1:
            return self._build_1d_mixed_matrix(
                self.m,
                self._spacing_for_dimension(0),
                self.left,
                self.coeffs_left,
                self.right,
                self.coeffs_right,
            )

        if self.grid.ndim == 2:
            assert self.bottom is not None and self.coeffs_bottom is not None
            assert self.top is not None and self.coeffs_top is not None
            Bm = self._build_1d_mixed_matrix(
                self.m,
                self._spacing_for_dimension(0),
                self.left,
                self.coeffs_left,
                self.right,
                self.coeffs_right,
            )
            Bn = self._build_1d_mixed_matrix(
                self.n,
                self._spacing_for_dimension(1),
                self.bottom,
                self.coeffs_bottom,
                self.top,
                self.coeffs_top,
            )

            Im = sparse.eye(self.m + 2, format="csr")
            In = sparse.eye(self.n + 2, format="lil")
            In[0, 0] = 0.0
            In[-1, -1] = 0.0
            In = In.tocsr()

            BC1 = sparse.kron(In, Bm, format="csr")
            BC2 = sparse.kron(Bn, Im, format="csr")
            return (BC1 + BC2).tocsr()

        assert self.bottom is not None and self.coeffs_bottom is not None
        assert self.top is not None and self.coeffs_top is not None
        assert self.front is not None and self.coeffs_front is not None
        assert self.back is not None and self.coeffs_back is not None

        Bm = self._build_1d_mixed_matrix(
            self.m,
            self._spacing_for_dimension(0),
            self.left,
            self.coeffs_left,
            self.right,
            self.coeffs_right,
        )
        Bn = self._build_1d_mixed_matrix(
            self.n,
            self._spacing_for_dimension(1),
            self.bottom,
            self.coeffs_bottom,
            self.top,
            self.coeffs_top,
        )
        Bo = self._build_1d_mixed_matrix(
            self.o,
            self._spacing_for_dimension(2),
            self.front,
            self.coeffs_front,
            self.back,
            self.coeffs_back,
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
