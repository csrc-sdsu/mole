"""
SPDX-License-Identifier: GPL-3.0-or-later
© 2008-2024 San Diego State University Research Foundation (SDSURF).
See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
"""

import numpy as np
import pytest

from pymole import (
    Grid,
    Interpol,
    InterpolCtoF,
    InterpolCtoN,
    InterpolFtoC,
    InterpolNtoC,
)


def _nonperiodic_centers(x0: float, x1: float, m: int) -> np.ndarray:
    dx = (x1 - x0) / m
    return np.concatenate(([x0], x0 + (np.arange(m) + 0.5) * dx, [x1]))


def _nonperiodic_faces(x0: float, x1: float, m: int) -> np.ndarray:
    return np.linspace(x0, x1, m + 1)


def _periodic_centers(x0: float, x1: float, m: int) -> np.ndarray:
    dx = (x1 - x0) / m
    return x0 + (np.arange(m) + 0.5) * dx


def _periodic_faces(x0: float, x1: float, m: int) -> np.ndarray:
    dx = (x1 - x0) / m
    return x0 + np.arange(m) * dx


class TestInterpol:
    def test_1d_shapes_weights_and_parity_with_order2(self):
        m = 7
        grid = Grid.generate(0.0, 2.0, shape=m + 1)

        I_cf = Interpol(grid, c=0.5, dual=False).matrix
        I_fc = Interpol(grid, c=0.5, dual=True).matrix
        assert I_cf.shape == (m + 1, m + 2)
        assert I_fc.shape == (m + 2, m + 1)

        # Matches order-2 InterpolCtoF and InterpolFtoC in 1D
        assert np.allclose(
            (I_cf - InterpolCtoF(grid, accuracy_order=2).matrix).toarray(), 0.0
        )
        assert np.allclose(
            (I_fc - InterpolFtoC(grid, accuracy_order=2).matrix).toarray(), 0.0
        )

        # Weighted convex combination check
        c = 0.25
        Iw = Interpol(grid, c=c, dual=False).matrix
        u = np.arange(m + 2, dtype=float)
        res = Iw @ u
        assert res[0] == u[0]
        assert res[-1] == u[-1]
        assert np.allclose(res[1:-1], c * u[1:-2] + (1.0 - c) * u[2:-1])

        Iw_dual = Interpol(grid, c=c, dual=True).matrix
        v = np.arange(m + 1, dtype=float)
        res_d = Iw_dual @ v
        assert res_d[0] == v[0]
        assert res_d[-1] == v[-1]
        assert np.allclose(res_d[1:-1], c * v[:-1] + (1.0 - c) * v[1:])

    @pytest.mark.parametrize("indexing", ["xy", "ij"])
    def test_2d_non_square_shapes_and_linear_exactness(self, indexing: str):
        m, n = 6, 8
        grid = Grid.generate(
            [0.0, 0.0], [1.8, 3.2], shape=[m + 1, n + 1], indexing=indexing
        )
        I_cf = Interpol(grid, c=0.5, dual=False).matrix
        I_fc = Interpol(grid, c=0.5, dual=True).matrix

        n_faces = 2 * m * n + m + n
        n_cells = (m + 2) * (n + 2)
        assert I_cf.shape == (n_faces, n_cells)
        assert I_fc.shape == (n_cells, n_faces)

        xc = _nonperiodic_centers(0.0, 1.8, m)
        yc = _nonperiodic_centers(0.0, 3.2, n)
        xf = _nonperiodic_faces(0.0, 1.8, m)
        yf = _nonperiodic_faces(0.0, 3.2, n)

        Xc, Yc = np.meshgrid(xc, yc, indexing="xy")

        def f(x, y):
            return 2.3 * x - 1.7 * y + 0.9

        out = I_cf @ f(Xc, Yc).ravel()
        u_fx = out[: n * (m + 1)].reshape(n, m + 1)
        u_fy = out[n * (m + 1) :].reshape(n + 1, m)

        Xfx, Yfx = np.meshgrid(xf, yc[1:-1], indexing="xy")
        Xfy, Yfy = np.meshgrid(xc[1:-1], yf, indexing="xy")
        assert np.allclose(u_fx, f(Xfx, Yfx), atol=1e-12)
        assert np.allclose(u_fy, f(Xfy, Yfy), atol=1e-12)

        # Dual (faces-to-centers) adds the two interpolated components onto cell centers
        in_faces = np.concatenate([f(Xfx, Yfx).ravel(), f(Xfy, Yfy).ravel()])
        back = (I_fc @ in_faces).reshape(n + 2, m + 2)
        expected_inner = 2.0 * f(Xc[1:-1, 1:-1], Yc[1:-1, 1:-1])
        assert np.allclose(back[1:-1, 1:-1], expected_inner, atol=1e-12)
        assert np.allclose(back[1:-1, 0], f(Xc[1:-1, 0], Yc[1:-1, 0]), atol=1e-12)
        assert np.allclose(back[0, 1:-1], f(Xc[0, 1:-1], Yc[0, 1:-1]), atol=1e-12)

    @pytest.mark.parametrize("indexing", ["xy", "ij"])
    def test_3d_non_cubic_shapes_and_linear_exactness(self, indexing: str):
        m, n, o = 5, 6, 7
        grid = Grid.generate(
            [0.0, 0.0, 0.0],
            [1.0, 1.5, 2.1],
            shape=[m + 1, n + 1, o + 1],
            indexing=indexing,
        )
        I_cf = Interpol(grid, c=(0.5, 0.5, 0.5), dual=False).matrix
        I_fc = Interpol(grid, c=(0.5, 0.5, 0.5), dual=True).matrix

        n_faces = 3 * m * n * o + m * n + m * o + n * o
        n_cells = (m + 2) * (n + 2) * (o + 2)
        assert I_cf.shape == (n_faces, n_cells)
        assert I_fc.shape == (n_cells, n_faces)

        xc = _nonperiodic_centers(0.0, 1.0, m)
        yc = _nonperiodic_centers(0.0, 1.5, n)
        zc = _nonperiodic_centers(0.0, 2.1, o)
        xf = _nonperiodic_faces(0.0, 1.0, m)
        yf = _nonperiodic_faces(0.0, 1.5, n)
        zf = _nonperiodic_faces(0.0, 2.1, o)

        Zc, Yc, Xc = np.meshgrid(zc, yc, xc, indexing="ij")

        def f(x, y, z):
            return 1.1 * x - 0.7 * y + 2.2 * z - 0.3

        out = I_cf @ f(Xc, Yc, Zc).ravel()
        n1 = o * n * (m + 1)
        n2 = o * (n + 1) * m
        u_fx = out[:n1].reshape(o, n, m + 1)
        u_fy = out[n1 : n1 + n2].reshape(o, n + 1, m)
        u_fz = out[n1 + n2 :].reshape(o + 1, n, m)

        Z1, Y1, X1 = np.meshgrid(zc[1:-1], yc[1:-1], xf, indexing="ij")
        Z2, Y2, X2 = np.meshgrid(zc[1:-1], yf, xc[1:-1], indexing="ij")
        Z3, Y3, X3 = np.meshgrid(zf, yc[1:-1], xc[1:-1], indexing="ij")
        assert np.allclose(u_fx, f(X1, Y1, Z1), atol=1e-12)
        assert np.allclose(u_fy, f(X2, Y2, Z2), atol=1e-12)
        assert np.allclose(u_fz, f(X3, Y3, Z3), atol=1e-12)

        in_faces = np.concatenate(
            [f(X1, Y1, Z1).ravel(), f(X2, Y2, Z2).ravel(), f(X3, Y3, Z3).ravel()]
        )
        back = (I_fc @ in_faces).reshape(o + 2, n + 2, m + 2)
        assert np.allclose(
            back[1:-1, 1:-1, 1:-1],
            3.0 * f(Xc[1:-1, 1:-1, 1:-1], Yc[1:-1, 1:-1, 1:-1], Zc[1:-1, 1:-1, 1:-1]),
            atol=1e-12,
        )


class TestHighOrderInterpolators:
    @pytest.mark.parametrize("order", [2, 4, 6, 8])
    def test_1d_polynomial_exactness_nonperiodic(self, order: int):
        m = 2 * order + 4
        grid = Grid.generate(0.0, 2.0, shape=m + 1)
        xc = _nonperiodic_centers(0.0, 2.0, m)
        xf = _nonperiodic_faces(0.0, 2.0, m)

        I_cf = InterpolCtoF(grid, accuracy_order=order).matrix
        I_fc = InterpolFtoC(grid, accuracy_order=order).matrix
        I_cn = InterpolCtoN(grid, accuracy_order=order).matrix
        I_nc = InterpolNtoC(grid, accuracy_order=order).matrix

        assert I_cf.shape == (m + 1, m + 2)
        assert I_fc.shape == (m + 2, m + 1)
        assert np.allclose((I_cf - I_cn).toarray(), 0.0)
        assert np.allclose((I_fc - I_nc).toarray(), 0.0)

        for deg in range(order):
            # Shift x to [-1, 1] for well-conditioned monomials up to degree 7
            sc = xc - 1.0
            sf = xf - 1.0
            assert np.allclose(I_cf @ (sc**deg), sf**deg, atol=1e-11)
            assert np.allclose(I_fc @ (sf**deg), sc**deg, atol=1e-11)

    @pytest.mark.parametrize("order", [2, 4, 6, 8])
    def test_1d_periodic_transpose_duality_and_convergence(self, order: int):
        # Verify transpose duality and O(h^order) convergence on periodic sin(2*pi*x)
        errors_cf = []
        errors_fc = []
        for m in [2 * order + 8, 2 * (2 * order + 8)]:
            grid = Grid.generate(0.0, 1.0, shape=m + 1)
            I_cf = InterpolCtoF(grid, accuracy_order=order, periodic=True).matrix
            I_fc = InterpolFtoC(grid, accuracy_order=order, periodic=True).matrix
            I_cf_dc = InterpolCtoF(
                grid, accuracy_order=order, dc=[0, 0], nc=[0, 0]
            ).matrix
            I_cn = InterpolCtoN(grid, accuracy_order=order, periodic=True).matrix
            I_nc = InterpolNtoC(grid, accuracy_order=order, periodic=True).matrix

            assert I_cf.shape == (m, m)
            assert I_fc.shape == (m, m)
            assert np.allclose((I_cf - I_cf_dc).toarray(), 0.0)
            assert np.allclose((I_cf.T - I_fc).toarray(), 0.0, atol=1e-15)
            assert np.allclose((I_cn.T - I_nc).toarray(), 0.0, atol=1e-15)

            xc = _periodic_centers(0.0, 1.0, m)
            xf = _periodic_faces(0.0, 1.0, m)
            uc = np.sin(2.0 * np.pi * xc) + 0.5 * np.cos(4.0 * np.pi * xc)
            uf = np.sin(2.0 * np.pi * xf) + 0.5 * np.cos(4.0 * np.pi * xf)

            errors_cf.append(np.max(np.abs(I_cf @ uc - uf)))
            errors_fc.append(np.max(np.abs(I_fc @ uf - uc)))

        rate_cf = np.log2(errors_cf[0] / errors_cf[1])
        rate_fc = np.log2(errors_fc[0] / errors_fc[1])
        assert rate_cf >= order - 0.25
        assert rate_fc >= order - 0.25

    @pytest.mark.parametrize("order", [2, 4, 6])
    def test_1d_nonperiodic_convergence_order(self, order: int):
        errors_cf = []
        errors_fc = []
        for m in [2 * order + 6, 2 * (2 * order + 6)]:
            grid = Grid.generate(0.0, 1.0, shape=m + 1)
            I_cf = InterpolCtoF(grid, accuracy_order=order).matrix
            I_fc = InterpolFtoC(grid, accuracy_order=order).matrix
            xc = _nonperiodic_centers(0.0, 1.0, m)
            xf = _nonperiodic_faces(0.0, 1.0, m)
            errors_cf.append(np.max(np.abs(I_cf @ np.exp(xc) - np.exp(xf))))
            errors_fc.append(np.max(np.abs(I_fc @ np.exp(xf) - np.exp(xc))))
        assert np.log2(errors_cf[0] / errors_cf[1]) >= order - 0.25
        assert np.log2(errors_fc[0] / errors_fc[1]) >= order - 0.25

    @pytest.mark.parametrize("order", [2, 4, 6, 8])
    def test_2d_ctof_ftoc_cton_ntoc_nonperiodic(self, order: int):
        m = 2 * order + 2
        n = 2 * order + 4
        grid = Grid.generate([0.0, 0.0], [1.4, 1.8], shape=[m + 1, n + 1])

        xc = _nonperiodic_centers(0.0, 1.4, m)
        yc = _nonperiodic_centers(0.0, 1.8, n)
        xf = _nonperiodic_faces(0.0, 1.4, m)
        yf = _nonperiodic_faces(0.0, 1.8, n)

        Xc, Yc = np.meshgrid(xc, yc, indexing="xy")
        Xn, Yn = np.meshgrid(xf, yf, indexing="xy")
        Xfx, Yfx = np.meshgrid(xf, yc[1:-1], indexing="xy")
        Xfy, Yfy = np.meshgrid(xc[1:-1], yf, indexing="xy")

        # Polynomial of degree (order - 1) in each coordinate (exact for order k)
        deg = order - 1

        def p(x, y):
            return (
                (x - 0.7) ** deg + 0.6 * (y - 0.9) ** deg - 0.4 * (x - 0.7) * (y - 0.9)
            )

        def q(x, y):
            return 0.5 * (x - 0.7) ** deg - (y - 0.9) ** deg + 1.2

        # CtoN and NtoC
        I_cn = InterpolCtoN(grid, accuracy_order=order).matrix
        I_nc = InterpolNtoC(grid, accuracy_order=order).matrix
        assert I_cn.shape == ((n + 1) * (m + 1), (n + 2) * (m + 2))
        assert I_nc.shape == ((n + 2) * (m + 2), (n + 1) * (m + 1))
        assert np.allclose(
            (I_cn @ p(Xc, Yc).ravel()).reshape(n + 1, m + 1), p(Xn, Yn), atol=1e-10
        )
        assert np.allclose(
            (I_nc @ p(Xn, Yn).ravel()).reshape(n + 2, m + 2), p(Xc, Yc), atol=1e-10
        )

        # CtoF and FtoC (2-component block-diagonal vector interpolators)
        I_cf = InterpolCtoF(grid, accuracy_order=order).matrix
        I_fc = InterpolFtoC(grid, accuracy_order=order).matrix
        n_cells = (m + 2) * (n + 2)
        n_fx = n * (m + 1)
        n_fy = (n + 1) * m
        assert I_cf.shape == (n_fx + n_fy, 2 * n_cells)
        assert I_fc.shape == (2 * n_cells, n_fx + n_fy)

        vec_c = np.concatenate([p(Xc, Yc).ravel(), q(Xc, Yc).ravel()])
        vec_f = I_cf @ vec_c
        assert np.allclose(vec_f[:n_fx].reshape(n, m + 1), p(Xfx, Yfx), atol=1e-10)
        assert np.allclose(vec_f[n_fx:].reshape(n + 1, m), q(Xfy, Yfy), atol=1e-10)

        back_c = I_fc @ np.concatenate([p(Xfx, Yfx).ravel(), q(Xfy, Yfy).ravel()])
        bx = back_c[:n_cells].reshape(n + 2, m + 2)
        by = back_c[n_cells:].reshape(n + 2, m + 2)
        # x-component recovers interior y rows; y-component recovers interior x cols
        assert np.allclose(bx[1:-1, :], p(Xc[1:-1, :], Yc[1:-1, :]), atol=1e-10)
        assert np.allclose(bx[0, :], 0.0, atol=1e-12)
        assert np.allclose(bx[-1, :], 0.0, atol=1e-12)
        assert np.allclose(by[:, 1:-1], q(Xc[:, 1:-1], Yc[:, 1:-1]), atol=1e-10)
        assert np.allclose(by[:, 0], 0.0, atol=1e-12)
        assert np.allclose(by[:, -1], 0.0, atol=1e-12)

    def test_2d_mixed_periodic_nonperiodic_axes(self):
        # Periodic in x, non-periodic in y (matching dc=[0, 0, 1, 1], nc=[0, 0, 0, 0])
        order = 4
        n = 12

        def f(x, y):
            return np.sin(2.0 * np.pi * x) * (y**3 - 1.2 * y + 0.5)

        errors = []
        for m in (16, 32):
            grid = Grid.generate([0.0, 0.0], [1.0, 1.5], shape=[m + 1, n + 1])

            I_cn_flag = InterpolCtoN(grid, order, periodic=(True, False)).matrix
            I_cn_dc = InterpolCtoN(grid, order, dc=[0, 0, 1, 1], nc=[0, 0, 0, 0]).matrix
            assert np.allclose((I_cn_flag - I_cn_dc).toarray(), 0.0)
            assert I_cn_flag.shape == ((n + 1) * m, (n + 2) * m)

            I_cf_flag = InterpolCtoF(grid, order, periodic=(True, False)).matrix
            I_cf_dc = InterpolCtoF(grid, order, dc=[0, 0, 1, 1], nc=[0, 0, 0, 0]).matrix
            assert np.allclose((I_cf_flag - I_cf_dc).toarray(), 0.0)
            assert I_cf_flag.shape == (n * m + (n + 1) * m, 2 * (n + 2) * m)

            xc = _periodic_centers(0.0, 1.0, m)
            xf = _periodic_faces(0.0, 1.0, m)
            yc = _nonperiodic_centers(0.0, 1.5, n)
            yf = _nonperiodic_faces(0.0, 1.5, n)

            Xc, Yc = np.meshgrid(xc, yc, indexing="xy")
            Xn, Yn = np.meshgrid(xf, yf, indexing="xy")
            approx = (I_cn_flag @ f(Xc, Yc).ravel()).reshape(n + 1, m)
            errors.append(np.max(np.abs(approx - f(Xn, Yn))))

        # Exact in y (degree 3) and 4th-order convergent in periodic x
        assert errors[1] < 1e-4
        assert np.log2(errors[0] / errors[1]) >= 3.9

        # Full periodic transpose duality in 2D
        grid = Grid.generate([0.0, 0.0], [1.0, 1.5], shape=[17, n + 1])
        I_cf_p = InterpolCtoF(grid, order, periodic=True).matrix
        I_fc_p = InterpolFtoC(grid, order, periodic=True).matrix
        assert np.allclose((I_cf_p.T - I_fc_p).toarray(), 0.0, atol=1e-15)

    @pytest.mark.parametrize("order", [2, 4])
    def test_3d_all_four_high_order_operators(self, order: int):
        m, n, o = 2 * order + 1, 2 * order + 2, 2 * order + 3
        grid = Grid.generate(
            [0.0, 0.0, 0.0], [1.0, 1.2, 1.5], shape=[m + 1, n + 1, o + 1]
        )
        xc = _nonperiodic_centers(0.0, 1.0, m)
        yc = _nonperiodic_centers(0.0, 1.2, n)
        zc = _nonperiodic_centers(0.0, 1.5, o)
        xf = _nonperiodic_faces(0.0, 1.0, m)
        yf = _nonperiodic_faces(0.0, 1.2, n)
        zf = _nonperiodic_faces(0.0, 1.5, o)

        Zc, Yc, Xc = np.meshgrid(zc, yc, xc, indexing="ij")
        Zn, Yn, Xn = np.meshgrid(zf, yf, xf, indexing="ij")
        Z1, Y1, X1 = np.meshgrid(zc[1:-1], yc[1:-1], xf, indexing="ij")
        Z2, Y2, X2 = np.meshgrid(zc[1:-1], yf, xc[1:-1], indexing="ij")
        Z3, Y3, X3 = np.meshgrid(zf, yc[1:-1], xc[1:-1], indexing="ij")

        deg = order - 1

        def f(x, y, z):
            return (x - 0.5) ** deg - 0.7 * (y - 0.6) ** deg + 0.4 * (z - 0.75) ** deg

        I_cn = InterpolCtoN(grid, accuracy_order=order).matrix
        I_nc = InterpolNtoC(grid, accuracy_order=order).matrix
        assert I_cn.shape == ((o + 1) * (n + 1) * (m + 1), (o + 2) * (n + 2) * (m + 2))
        assert I_nc.shape == ((o + 2) * (n + 2) * (m + 2), (o + 1) * (n + 1) * (m + 1))
        assert np.allclose(
            (I_cn @ f(Xc, Yc, Zc).ravel()).reshape(o + 1, n + 1, m + 1),
            f(Xn, Yn, Zn),
            atol=1e-10,
        )
        assert np.allclose(
            (I_nc @ f(Xn, Yn, Zn).ravel()).reshape(o + 2, n + 2, m + 2),
            f(Xc, Yc, Zc),
            atol=1e-10,
        )

        I_cf = InterpolCtoF(grid, accuracy_order=order).matrix
        I_fc = InterpolFtoC(grid, accuracy_order=order).matrix
        n_cells = (m + 2) * (n + 2) * (o + 2)
        n1 = o * n * (m + 1)
        n2 = o * (n + 1) * m
        n3 = (o + 1) * n * m
        assert I_cf.shape == (n1 + n2 + n3, 3 * n_cells)
        assert I_fc.shape == (3 * n_cells, n1 + n2 + n3)

        vc = np.concatenate([f(Xc, Yc, Zc).ravel()] * 3)
        vf = I_cf @ vc
        assert np.allclose(vf[:n1].reshape(o, n, m + 1), f(X1, Y1, Z1), atol=1e-10)
        assert np.allclose(
            vf[n1 : n1 + n2].reshape(o, n + 1, m), f(X2, Y2, Z2), atol=1e-10
        )
        assert np.allclose(
            vf[n1 + n2 :].reshape(o + 1, n, m), f(X3, Y3, Z3), atol=1e-10
        )

        back = I_fc @ vf
        bx = back[:n_cells].reshape(o + 2, n + 2, m + 2)
        by = back[n_cells : 2 * n_cells].reshape(o + 2, n + 2, m + 2)
        bz = back[2 * n_cells :].reshape(o + 2, n + 2, m + 2)
        expected_c = f(Xc, Yc, Zc)
        assert np.allclose(bx[1:-1, 1:-1, :], expected_c[1:-1, 1:-1, :], atol=1e-10)
        assert np.allclose(by[1:-1, :, 1:-1], expected_c[1:-1, :, 1:-1], atol=1e-10)
        assert np.allclose(bz[:, 1:-1, 1:-1], expected_c[:, 1:-1, 1:-1], atol=1e-10)

        # Full periodic transpose duality in 3D
        I_cf_p = InterpolCtoF(grid, accuracy_order=order, periodic=True).matrix
        I_fc_p = InterpolFtoC(grid, accuracy_order=order, periodic=True).matrix
        I_cn_p = InterpolCtoN(grid, accuracy_order=order, periodic=True).matrix
        I_nc_p = InterpolNtoC(grid, accuracy_order=order, periodic=True).matrix
        assert np.allclose((I_cf_p.T - I_fc_p).toarray(), 0.0, atol=1e-15)
        assert np.allclose((I_cn_p.T - I_nc_p).toarray(), 0.0, atol=1e-15)

    def test_validation_errors(self):
        g1 = Grid.generate(0.0, 1.0, shape=10)
        g2 = Grid.generate([0.0, 0.0], [1.0, 1.0], shape=[10, 10])
        g1_small = Grid.generate(0.0, 1.0, shape=4)

        with pytest.raises(ValueError, match="at least 4 cells"):
            Interpol(g1_small)

        with pytest.raises(ValueError, match="0.0 <= c <= 1.0"):
            Interpol(g1, c=1.5)

        with pytest.raises(TypeError, match="not bool"):
            Interpol(g1, c=True)

        with pytest.raises(ValueError, match="2-element sequence"):
            Interpol(g2, c=[0.5, 0.5, 0.5])

        with pytest.raises(ValueError, match="Unsupported order"):
            InterpolCtoF(g1, accuracy_order=3)

        with pytest.raises(ValueError, match="at least 9 cells"):
            InterpolCtoF(Grid.generate(0.0, 1.0, shape=9), accuracy_order=4)

        with pytest.raises(ValueError, match="not both"):
            InterpolCtoF(g1, 2, dc=[1, 1], nc=[0, 0], periodic=False)

        with pytest.raises(ValueError, match="provided together"):
            InterpolCtoF(g1, 2, dc=[1, 1])

        with pytest.raises(ValueError, match="length 4"):
            InterpolCtoN(g2, 2, dc=[1, 1], nc=[0, 0])

        with pytest.raises(ValueError, match="2-element sequence"):
            InterpolNtoC(g2, 2, periodic=[True])

        assert InterpolCtoF.minimum_cells_for_order(6) == 13
        with pytest.raises(ValueError, match="Unsupported order"):
            InterpolCtoF.minimum_cells_for_order(10)
