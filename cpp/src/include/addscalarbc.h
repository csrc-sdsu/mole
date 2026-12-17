/*
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Copyright (c) 2008-2024 San Diego State University Research Foundation
 * (SDSURF).
 * See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
 */

/*
 * @file addscalarbc.h
 *
 * @brief Applies scalar boundary conditions to a linear system built
 * on a MOLE 2.0 grid.
 *
 * @date 2026/12/15
 *
 */

#ifndef CPP_SRC_INCLUDE_ADDSCALARBC_H_
#define CPP_SRC_INCLUDE_ADDSCALARBC_H_

#include "MOLE_bcs.h"

/**
 * @brief Applies boundary conditions to the system A*u = b.
 *
 * Works for 1D, 2D and 3D grids. Everything it needs about the grid
 * is stored in bc, which was built from it.
 *
 * On every non-periodic side of the grid, the rows of A and b that
 * belong to the boundary points are replaced by
 *
 *      alpha*u + beta*du/dn = v,     n = outward normal
 *
 * with alpha and beta taken from bc and v from values. The remaining
 * rows are unchanged. Periodic sides have no boundary and are
 * skipped; on a fully periodic grid A and b are left as they are.
 *
 * Along each axis the system has m+2 points when the axis is not
 * periodic and m points when it is, as in the Laplacian. Points are
 * ordered x fastest, then y, then z.
 *
 * Values per side: the points of a side are filled in that same
 * order. Points shared by two sides belong to the side on the later
 * axis (z over y over x). For a grid with no periodic axis:
 *
 *   1D: left, right  1
 *   2D: left, right  n           bottom, top  m+2
 *   3D: left, right  n*o         bottom, top  (m+2)*o
 *       front, back  (m+2)*(n+2)
 *
 * On a periodic axis, use m instead of m+2 (or n instead of n+2).
 * As in legacy addScalarBC the count is not checked: extra values
 * are ignored, and points without a value get 0.
 *
 * Errors are logged on bc, which is why it is not const. A and b are
 * modified only when every check passes. The checks are:
 *   1. bc and values have no errors;
 *   2. the grid is uniform;
 *   3. bc and values have the same number of sides;
 *   4. A is square and b has one entry per row of A;
 *   5. when some beta is nonzero, k is 2, 4, 6 or 8 and the axis of
 *      that side has at least 2k cells. With Dirichlet conditions
 *      only, k is not used.
 * As in legacy, the size of A is not compared with the grid: A and b
 * must be built on the same grid as bc.
 * An error stays on bc, so build a new BC before trying again.
 *
 * Usage (1D, u'(0) = 0 and u(1) = 0):
 * @code
 *   grid1D g(p);
 *   Laplacian L(k, g);
 *   sp_mat A = -L.getMatrix();
 *   vec b(p.m + 2, fill::ones);
 *
 *   BC bc({0.0, 1.0}, {1.0, 0.0}, g);
 *   BCValues v({array1D(1, 0.0), array1D(1, 0.0)}, g);
 *
 *   addScalarBC(A, b, k, bc, v);
 *   if (bc.hasBCErrors())
 *       bc.printBCErrors();
 * @endcode
 *
 * @param A      System matrix, modified in place.
 * @param b      Right-hand side, modified in place.
 * @param k      Order of accuracy of du/dn (2, 4, 6 or 8).
 * @param bc     Boundary coefficients; receives any error.
 * @param values Boundary values.
 */
// NOLINTNEXTLINE(runtime/references)
void addScalarBC(sp_mat &A, vec &b, u16 k, BC &bc, const BCValues &values);

// NOLINTNEXTLINE(whitespace/comments)
#endif // CPP_SRC_INCLUDE_ADDSCALARBC_H_
