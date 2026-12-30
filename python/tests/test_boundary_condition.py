"""
SPDX-License-Identifier: GPL-3.0-or-later
© 2008-2024 San Diego State University Research Foundation (SDSURF).
See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
"""

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import spsolve

from pymole import (
    BoundaryCondition,
    Grid,
    Laplacian,
    MixedBoundaryCondition,
    RobinBoundaryCondition,
)


def _staggered_1d_centers(x0: float, x1: float, m: int) -> np.ndarray:
    dx = (x1 - x0) / m
    return np.concatenate(([x0], x0 + (np.arange(m) + 0.5) * dx, [x1]))


def _mimetic_1d_laplacian(m: int, dx: float, order: int) -> sparse.csr_matrix:
    grid_1d = Grid(np.arange(m + 1, dtype=float) * dx)
    return Laplacian(grid_1d, accuracy_order=order).matrix


def _mimetic_2d_laplacian(
    m: int, dx: float, n: int, dy: float, order: int
) -> sparse.csr_matrix:
    """Build 2D staggered cell-center mimetic Laplacian matching MOLE's layout."""
    Lx = _mimetic_1d_laplacian(m, dx, order)
    Ly = _mimetic_1d_laplacian(n, dy, order)
    Im = sparse.eye(m + 2, format="lil")
    Im[0, 0] = 0.0
    Im[-1, -1] = 0.0
    In = sparse.eye(n + 2, format="lil")
    In[0, 0] = 0.0
    In[-1, -1] = 0.0
    return (
        sparse.kron(In.tocsr(), Lx, format="csr")
        + sparse.kron(Ly, Im.tocsr(), format="csr")
    ).tocsr()


def _mimetic_3d_laplacian(
    m: int, dx: float, n: int, dy: float, o: int, dz: float, order: int
) -> sparse.csr_matrix:
    """Build 3D staggered cell-center mimetic Laplacian matching MOLE's layout."""
    Lx = _mimetic_1d_laplacian(m, dx, order)
    Ly = _mimetic_1d_laplacian(n, dy, order)
    Lz = _mimetic_1d_laplacian(o, dz, order)

    def _interior_eye(size: int) -> sparse.csr_matrix:
        eye = sparse.eye(size + 2, format="lil")
        eye[0, 0] = 0.0
        eye[-1, -1] = 0.0
        return eye.tocsr()

    Im = _interior_eye(m)
    In = _interior_eye(n)
    Io = _interior_eye(o)
    return (
        sparse.kron(sparse.kron(Io, In, format="csr"), Lx, format="csr")
        + sparse.kron(sparse.kron(Io, Ly, format="csr"), Im, format="csr")
        + sparse.kron(sparse.kron(Lz, In, format="csr"), Im, format="csr")
    ).tocsr()


class TestRobinBoundaryCondition:
    @pytest.mark.parametrize("order", [2, 4, 6])
    def test_1d_shape_and_exact_polynomial_operator(self, order: int):
        m = 2 * order + 4
        grid = Grid.generate(0.0, 2.0, shape=m + 1)
        a, b = 1.5, 0.7
        bc = RobinBoundaryCondition(
            grid,
            accuracy_order=order,
            dirichlet_coefficient=a,
            neumann_coefficient=b,
        )
        assert bc.isImplemented()
        assert BoundaryCondition.hasImplemented(bc)

        M = bc.matrix
        assert M is bc.matrix  # cached_property-like caching
        assert M.shape == (m + 2, m + 2)

        x = _staggered_1d_centers(0.0, 2.0, m)
        # Degree <= order polynomial is differentiated exactly at order k.
        u = 0.4 * x**order - 1.2 * x**2 + 2.5 * x - 0.8
        du = 0.4 * order * x ** (order - 1) - 2.4 * x + 2.5
        res = M @ u

        assert np.allclose(res[1:-1], 0.0, atol=1e-12)
        assert np.isclose(res[0], a * u[0] - b * du[0], rtol=1e-10, atol=1e-10)
        assert np.isclose(res[-1], a * u[-1] + b * du[-1], rtol=1e-10, atol=1e-10)

    @pytest.mark.parametrize("order", [2, 4, 6])
    @pytest.mark.parametrize("indexing", ["xy", "ij"])
    def test_2d_rectangular_robin_exact_operator(self, order: int, indexing: str):
        m = 2 * order + 3
        n = 2 * order + 6  # deliberately rectangular m != n and dx != dy
        grid = Grid.generate(
            [0.0, 0.0], [1.5, 2.7], shape=[m + 1, n + 1], indexing=indexing
        )
        a, b = 2.0, 0.5
        bc = RobinBoundaryCondition(
            grid,
            accuracy_order=order,
            dirichlet_coefficient=a,
            neumann_coefficient=b,
        )
        assert bc.m == m
        assert bc.n == n
        M = bc.matrix
        assert M.shape == ((m + 2) * (n + 2), (m + 2) * (n + 2))

        xc = _staggered_1d_centers(0.0, 1.5, m)
        yc = _staggered_1d_centers(0.0, 2.7, n)
        X, Y = np.meshgrid(xc, yc, indexing="xy")  # shape (n+2, m+2): x fast, y slow

        # Polynomial of degree 2 (exact for all orders 2, 4, 6)
        U = 1.3 * X**2 - 0.8 * Y**2 + 0.5 * X * Y + 2.1 * X - 1.4 * Y + 3.0
        dUx = 2.6 * X + 0.5 * Y + 2.1
        dUy = -1.6 * Y + 0.5 * X - 1.4

        R = (M @ U.ravel()).reshape(n + 2, m + 2)

        assert np.allclose(R[1:-1, 1:-1], 0.0, atol=1e-11)
        # Left/right interior y rows
        assert np.allclose(
            R[1:-1, 0], a * U[1:-1, 0] - b * dUx[1:-1, 0], rtol=1e-10, atol=1e-10
        )
        assert np.allclose(
            R[1:-1, -1], a * U[1:-1, -1] + b * dUx[1:-1, -1], rtol=1e-10, atol=1e-10
        )
        # Bottom/top rows (including corners via kron(Bn, Im))
        assert np.allclose(R[0, :], a * U[0, :] - b * dUy[0, :], rtol=1e-10, atol=1e-10)
        assert np.allclose(
            R[-1, :], a * U[-1, :] + b * dUy[-1, :], rtol=1e-10, atol=1e-10
        )

    @pytest.mark.parametrize("order", [2, 4, 6])
    @pytest.mark.parametrize("indexing", ["xy", "ij"])
    def test_3d_noncubic_robin_exact_operator(self, order: int, indexing: str):
        m = 2 * order + 1
        n = 2 * order + 2
        o = 2 * order + 3  # deliberately non-cubic m != n != o and dx != dy != dz
        grid = Grid.generate(
            [0.0, 0.0, 0.0],
            [1.2, 1.9, 2.5],
            shape=[m + 1, n + 1, o + 1],
            indexing=indexing,
        )
        a, b = 1.25, 0.75
        bc = RobinBoundaryCondition(
            grid,
            accuracy_order=order,
            dirichlet_coefficient=a,
            neumann_coefficient=b,
        )
        assert (bc.m, bc.n, bc.o) == (m, n, o)
        M = bc.matrix
        expected_size = (m + 2) * (n + 2) * (o + 2)
        assert M.shape == (expected_size, expected_size)

        xc = _staggered_1d_centers(0.0, 1.2, m)
        yc = _staggered_1d_centers(0.0, 1.9, n)
        zc = _staggered_1d_centers(0.0, 2.5, o)
        # Flattened order: x fastest, y middle, z slowest -> shape (o+2, n+2, m+2)
        Z, Y, X = np.meshgrid(zc, yc, xc, indexing="ij")

        U = 0.7 * X**2 - 0.4 * Y**2 + 0.9 * Z**2 + 1.5 * X - 2.0 * Y + 0.8 * Z + 1.0
        dUx = 1.4 * X + 1.5
        dUy = -0.8 * Y - 2.0
        dUz = 1.8 * Z + 0.8

        R = (M @ U.ravel()).reshape(o + 2, n + 2, m + 2)

        assert np.allclose(R[1:-1, 1:-1, 1:-1], 0.0, atol=1e-10)
        # Left/right faces (strictly interior y, z)
        assert np.allclose(
            R[1:-1, 1:-1, 0],
            a * U[1:-1, 1:-1, 0] - b * dUx[1:-1, 1:-1, 0],
            rtol=1e-9,
            atol=1e-9,
        )
        assert np.allclose(
            R[1:-1, 1:-1, -1],
            a * U[1:-1, 1:-1, -1] + b * dUx[1:-1, 1:-1, -1],
            rtol=1e-9,
            atol=1e-9,
        )
        # Bottom/top faces (all x, strictly interior z)
        assert np.allclose(
            R[1:-1, 0, :],
            a * U[1:-1, 0, :] - b * dUy[1:-1, 0, :],
            rtol=1e-9,
            atol=1e-9,
        )
        assert np.allclose(
            R[1:-1, -1, :],
            a * U[1:-1, -1, :] + b * dUy[1:-1, -1, :],
            rtol=1e-9,
            atol=1e-9,
        )
        # Front/back faces (all x, y)
        assert np.allclose(
            R[0, :, :],
            a * U[0, :, :] - b * dUz[0, :, :],
            rtol=1e-9,
            atol=1e-9,
        )
        assert np.allclose(
            R[-1, :, :],
            a * U[-1, :, :] + b * dUz[-1, :, :],
            rtol=1e-9,
            atol=1e-9,
        )

    @pytest.mark.parametrize("order,min_rate", [(2, 1.9), (4, 3.8), (6, 5.5)])
    def test_1d_poisson_robin_bvp_convergence(self, order: int, min_rate: float):
        errors = []
        cell_counts = [2 * order + 4, 2 * (2 * order + 4)]
        a, b = 1.0, 1.0
        for m in cell_counts:
            grid = Grid.generate(0.0, 1.0, shape=m + 1)
            L = Laplacian(grid, accuracy_order=order).matrix
            BC = RobinBoundaryCondition(
                grid,
                accuracy_order=order,
                dirichlet_coefficient=a,
                neumann_coefficient=b,
            ).matrix
            x = _staggered_1d_centers(0.0, 1.0, m)
            rhs = np.exp(x)
            rhs[0] = 0.0  # a*e^0 - b*e^0 = 0
            rhs[-1] = 2.0 * np.exp(1.0)  # a*e^1 + b*e^1 = 2e
            u = spsolve(L + BC, rhs)
            errors.append(np.max(np.abs(u - np.exp(x))))
        rate = np.log2(errors[0] / errors[1])
        assert rate >= min_rate

    def test_2d_rectangular_poisson_robin_bvp_convergence(self):
        Lx, Ly = 1.5, 1.0
        a, b = 1.0, 0.5
        errors = []
        for m, n in [(10, 8), (20, 16)]:
            dx, dy = Lx / m, Ly / n
            grid = Grid.generate([0.0, 0.0], [Lx, Ly], shape=[m + 1, n + 1])
            L2 = _mimetic_2d_laplacian(m, dx, n, dy, order=2)
            BC2 = RobinBoundaryCondition(
                grid,
                accuracy_order=2,
                dirichlet_coefficient=a,
                neumann_coefficient=b,
            ).matrix

            xc = _staggered_1d_centers(0.0, Lx, m)
            yc = _staggered_1d_centers(0.0, Ly, n)
            X, Y = np.meshgrid(xc, yc, indexing="xy")

            # Smooth exact solution u(x, y) = exp(0.4*x) * cos(0.7*y)
            exact = np.exp(0.4 * X) * np.cos(0.7 * Y)
            ux = 0.4 * exact
            uy = -0.7 * np.exp(0.4 * X) * np.sin(0.7 * Y)
            lap_u = (0.4**2 - 0.7**2) * exact

            rhs = lap_u.copy()
            rhs[1:-1, 0] = a * exact[1:-1, 0] - b * ux[1:-1, 0]
            rhs[1:-1, -1] = a * exact[1:-1, -1] + b * ux[1:-1, -1]
            rhs[0, :] = a * exact[0, :] - b * uy[0, :]
            rhs[-1, :] = a * exact[-1, :] + b * uy[-1, :]

            sol = spsolve(L2 + BC2, rhs.ravel()).reshape(n + 2, m + 2)
            errors.append(np.max(np.abs(sol - exact)))

        rate = np.log2(errors[0] / errors[1])
        assert errors[-1] < 1e-3
        assert rate > 1.9

    def test_3d_noncubic_poisson_robin_bvp(self):
        Lx, Ly, Lz = 1.2, 0.9, 1.5
        m, n, o = 6, 7, 8
        dx, dy, dz = Lx / m, Ly / n, Lz / o
        a, b = 1.0, 0.4
        grid = Grid.generate([0.0, 0.0, 0.0], [Lx, Ly, Lz], shape=[m + 1, n + 1, o + 1])
        L3 = _mimetic_3d_laplacian(m, dx, n, dy, o, dz, order=2)
        BC3 = RobinBoundaryCondition(
            grid,
            accuracy_order=2,
            dirichlet_coefficient=a,
            neumann_coefficient=b,
        ).matrix

        xc = _staggered_1d_centers(0.0, Lx, m)
        yc = _staggered_1d_centers(0.0, Ly, n)
        zc = _staggered_1d_centers(0.0, Lz, o)
        Z, Y, X = np.meshgrid(zc, yc, xc, indexing="ij")

        # Quadratic exact solution: exact to machine precision for order 2!
        exact = 0.5 * X**2 - 0.3 * Y**2 + 0.4 * Z**2 + 0.2 * X - 0.6 * Y + 0.7 * Z + 1.0
        ux = X + 0.2
        uy = -0.6 * Y - 0.6
        uz = 0.8 * Z + 0.7
        rhs = np.full_like(exact, 1.0 - 0.6 + 0.8)

        rhs[1:-1, 1:-1, 0] = a * exact[1:-1, 1:-1, 0] - b * ux[1:-1, 1:-1, 0]
        rhs[1:-1, 1:-1, -1] = a * exact[1:-1, 1:-1, -1] + b * ux[1:-1, 1:-1, -1]
        rhs[1:-1, 0, :] = a * exact[1:-1, 0, :] - b * uy[1:-1, 0, :]
        rhs[1:-1, -1, :] = a * exact[1:-1, -1, :] + b * uy[1:-1, -1, :]
        rhs[0, :, :] = a * exact[0, :, :] - b * uz[0, :, :]
        rhs[-1, :, :] = a * exact[-1, :, :] + b * uz[-1, :, :]

        sol = spsolve(L3 + BC3, rhs.ravel()).reshape(o + 2, n + 2, m + 2)
        assert np.allclose(sol, exact, atol=1e-11)


class TestMixedBoundaryCondition:
    @pytest.mark.parametrize("order", [2, 4, 6])
    def test_matches_robin_when_all_faces_robin(self, order: int):
        a, b = 1.7, 0.35

        g1 = Grid.generate(0.0, 1.0, shape=2 * order + 3)
        r1 = RobinBoundaryCondition(g1, order, a, b).matrix
        m1 = MixedBoundaryCondition(g1, order, "Robin", [a, b], "Robin", [a, b]).matrix
        assert np.allclose((r1 - m1).toarray(), 0.0, atol=1e-15)

        g2 = Grid.generate([0.0, 0.0], [1.2, 1.8], shape=[2 * order + 2, 2 * order + 4])
        r2 = RobinBoundaryCondition(g2, order, a, b).matrix
        m2 = MixedBoundaryCondition(
            g2,
            order,
            "Robin",
            [a, b],
            "Robin",
            [a, b],
            "Robin",
            [a, b],
            "Robin",
            [a, b],
        ).matrix
        assert np.allclose((r2 - m2).toarray(), 0.0, atol=1e-15)

        g3 = Grid.generate(
            [0.0, 0.0, 0.0],
            [1.0, 1.4, 2.1],
            shape=[2 * order + 1, 2 * order + 2, 2 * order + 3],
        )
        r3 = RobinBoundaryCondition(g3, order, a, b).matrix
        m3 = MixedBoundaryCondition(
            g3,
            order,
            "Robin",
            [a, b],
            "Robin",
            [a, b],
            "Robin",
            [a, b],
            "Robin",
            [a, b],
            "Robin",
            [a, b],
            "Robin",
            [a, b],
        ).matrix
        assert np.allclose((r3 - m3).toarray(), 0.0, atol=1e-15)

    @pytest.mark.parametrize("order", [2, 4, 6])
    def test_1d_left_neumann_right_dirichlet_bvp(self, order: int):
        # Solve -u'' = 1 on [0, 1] with u'(0) = 0, u(1) = 0 -> u(x) = (1 - x^2)/2
        m = 2 * order + 4
        grid = Grid.generate(0.0, 1.0, shape=m + 1)
        L = Laplacian(grid, accuracy_order=order).matrix
        BC = MixedBoundaryCondition(
            grid,
            accuracy_order=order,
            left="Neumann",
            coeffs_left=1.0,
            right="Dirichlet",
            coeffs_right=[1.0],
        ).matrix

        rhs = np.ones(m + 2)
        rhs[0] = 0.0
        rhs[-1] = 0.0
        u = spsolve(-L + BC, rhs)

        x = _staggered_1d_centers(0.0, 1.0, m)
        exact = 0.5 * (1.0 - x**2)
        assert np.allclose(u, exact, atol=1e-12)

    @pytest.mark.parametrize("order", [2, 4])
    def test_2d_mixed_rectangular_bvp(self, order: int):
        Lx, Ly = 1.4, 1.1
        m, n = 2 * order + 4, 2 * order + 6
        dx, dy = Lx / m, Ly / n
        grid = Grid.generate([0.0, 0.0], [Lx, Ly], shape=[m + 1, n + 1])

        L2 = _mimetic_2d_laplacian(m, dx, n, dy, order=order)
        BC2 = MixedBoundaryCondition(
            grid,
            accuracy_order=order,
            left="Dirichlet",
            coeffs_left=2.0,
            right="Neumann",
            coeffs_right=0.8,
            bottom="Robin",
            coeffs_bottom=(1.5, 0.6),
            top="Dirichlet",
            coeffs_top=1.0,
        ).matrix

        xc = _staggered_1d_centers(0.0, Lx, m)
        yc = _staggered_1d_centers(0.0, Ly, n)
        X, Y = np.meshgrid(xc, yc, indexing="xy")

        exact = 0.6 * X**2 - 0.5 * Y**2 + 0.3 * X * Y - 0.7 * X + 1.2 * Y + 0.9
        ux = 1.2 * X + 0.3 * Y - 0.7
        uy = -1.0 * Y + 0.3 * X + 1.2

        rhs = np.full_like(exact, 1.2 - 1.0)
        rhs[1:-1, 0] = 2.0 * exact[1:-1, 0]
        rhs[1:-1, -1] = 0.8 * ux[1:-1, -1]
        rhs[0, :] = 1.5 * exact[0, :] - 0.6 * uy[0, :]
        rhs[-1, :] = 1.0 * exact[-1, :]

        sol = spsolve(L2 + BC2, rhs.ravel()).reshape(n + 2, m + 2)
        assert np.allclose(sol, exact, atol=1e-11)

    def test_3d_all_six_faces_mixed_bvp(self):
        Lx, Ly, Lz = 1.1, 1.3, 0.8
        m, n, o = 6, 5, 7
        dx, dy, dz = Lx / m, Ly / n, Lz / o
        grid = Grid.generate([0.0, 0.0, 0.0], [Lx, Ly, Lz], shape=[m + 1, n + 1, o + 1])

        L3 = _mimetic_3d_laplacian(m, dx, n, dy, o, dz, order=2)
        BC3 = MixedBoundaryCondition(
            grid,
            accuracy_order=2,
            left="Dirichlet",
            coeffs_left=[1.5],
            right="Neumann",
            coeffs_right=[0.7],
            bottom="Robin",
            coeffs_bottom=[1.2, 0.4],
            top="Dirichlet",
            coeffs_top=[2.0],
            front="Neumann",
            coeffs_front=[0.9],
            back="Robin",
            coeffs_back=[0.8, 0.5],
        ).matrix

        xc = _staggered_1d_centers(0.0, Lx, m)
        yc = _staggered_1d_centers(0.0, Ly, n)
        zc = _staggered_1d_centers(0.0, Lz, o)
        Z, Y, X = np.meshgrid(zc, yc, xc, indexing="ij")

        exact = 0.4 * X**2 + 0.3 * Y**2 - 0.5 * Z**2 + 0.8 * X - 0.4 * Y + 0.6 * Z + 1.0
        ux = 0.8 * X + 0.8
        uy = 0.6 * Y - 0.4
        uz = -1.0 * Z + 0.6

        rhs = np.full_like(exact, 0.8 + 0.6 - 1.0)
        rhs[1:-1, 1:-1, 0] = 1.5 * exact[1:-1, 1:-1, 0]
        rhs[1:-1, 1:-1, -1] = 0.7 * ux[1:-1, 1:-1, -1]
        rhs[1:-1, 0, :] = 1.2 * exact[1:-1, 0, :] - 0.4 * uy[1:-1, 0, :]
        rhs[1:-1, -1, :] = 2.0 * exact[1:-1, -1, :]
        rhs[0, :, :] = -0.9 * uz[0, :, :]
        rhs[-1, :, :] = 0.8 * exact[-1, :, :] + 0.5 * uz[-1, :, :]

        sol = spsolve(L3 + BC3, rhs.ravel()).reshape(o + 2, n + 2, m + 2)
        assert np.allclose(sol, exact, atol=1e-11)

    def test_pure_dirichlet_does_not_require_gradient_rows(self):
        grid = Grid.generate(0.0, 1.0, shape=7)
        M = MixedBoundaryCondition(grid, 2, "Dirichlet", 3.0, "Dirichlet", 4.0).matrix
        expected = np.zeros((8, 8))
        expected[0, 0] = 3.0
        expected[-1, -1] = 4.0
        assert np.allclose(M.toarray(), expected)

    def test_validation_errors(self):
        g1 = Grid.generate(0.0, 1.0, shape=7)
        g2 = Grid.generate([0.0, 0.0], [1.0, 1.0], shape=[7, 7])
        g3 = Grid.generate([0.0, 0.0, 0.0], [1.0, 1.0, 1.0], shape=[7, 7, 7])

        with pytest.raises(ValueError, match="Unsupported order"):
            RobinBoundaryCondition(g1, accuracy_order=8)

        with pytest.raises(ValueError, match="Unknown boundary condition"):
            MixedBoundaryCondition(g1, 2, "Periodic", 1.0, "Dirichlet", 1.0)

        with pytest.raises(ValueError, match="requires 2 coefficient"):
            MixedBoundaryCondition(g1, 2, "Robin", [1.0], "Dirichlet", [1.0])

        with pytest.raises(ValueError, match="requires 1 coefficient"):
            MixedBoundaryCondition(g1, 2, "Dirichlet", [1.0, 2.0], "Dirichlet", [1.0])

        with pytest.raises(TypeError, match="not bool"):
            RobinBoundaryCondition(g1, 2, dirichlet_coefficient=True)

        with pytest.raises(ValueError, match="finite"):
            RobinBoundaryCondition(g1, 2, neumann_coefficient=float("inf"))

        with pytest.raises(TypeError, match="not bool"):
            MixedBoundaryCondition(g1, 2, "Dirichlet", True, "Dirichlet", 1.0)

        with pytest.raises(ValueError, match="finite"):
            MixedBoundaryCondition(g1, 2, "Dirichlet", float("nan"), "Dirichlet", 1.0)

        with pytest.raises(ValueError, match="only left/right"):
            MixedBoundaryCondition(
                g1,
                2,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
                bottom="Dirichlet",
                coeffs_bottom=1.0,
            )

        with pytest.raises(ValueError, match="Unknown boundary condition"):
            MixedBoundaryCondition(g2, 2, "Dirichlet", 1.0, "Dirichlet", 1.0)

        with pytest.raises(ValueError, match="front/back"):
            MixedBoundaryCondition(
                g2,
                2,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
            )

        with pytest.raises(ValueError, match="Unknown boundary condition"):
            MixedBoundaryCondition(
                g3,
                2,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
                "Dirichlet",
                1.0,
            )

        small_1d = Grid.generate(0.0, 1.0, shape=4)
        with pytest.raises(ValueError, match="Number of cells"):
            _ = RobinBoundaryCondition(small_1d, accuracy_order=2).matrix

        reversed_1d = Grid(np.linspace(1.0, 0.0, 7))
        with pytest.raises(ValueError, match="strictly positive"):
            RobinBoundaryCondition(reversed_1d, accuracy_order=2)
