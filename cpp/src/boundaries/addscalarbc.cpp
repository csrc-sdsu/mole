/*
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Copyright (c) 2008-2024 San Diego State University Research
 * Foundation (SDSURF).
 * See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html
 * for details.
 */

/*
 * @file addscalarbc.cpp
 *
 * @brief Applies scalar boundary conditions to a linear system built
 * on a MOLE 2.0 grid.
 *
 * @date 2026/12/15
 *
 */
#include "addscalarbc.h"

#include <new>
#include <string>
#include <utility>
#include <vector>

#include "gradient.h"

namespace {

// location reported with every error logged in this file
const char LOC[] = "addScalarBC(A, b, k, bc, values)";

//
// What addScalarBC needs to know about one axis of the grid. points
// is the number of unknowns along the axis: the cell centers, plus
// the two boundary points when the axis is not periodic.
//
struct Axis {
  // name of the cell count: "m", "n" or "o"
  string name;
  size_t cells;
  Real h;
  bool periodic;

  size_t points() const { return periodic ? cells : cells + 2; }
};

// ============================================================================
// Checks
// ============================================================================

//
// checkSystem logs an error when A is not square or when b does not
// match A.
//
bool checkSystem(const sp_mat &A, const vec &b, BC &bc) {
  if (A.n_rows != A.n_cols) {
    bc.logBCErr(MOLE_ERR_UTILS_NOT_SQUARE, LOC,
                "A is " + to_string(A.n_rows) + " x " + to_string(A.n_cols));
    return false;
  }
  if (A.n_cols != b.n_elem) {
    bc.logBCErr(MOLE_ERR_UTILS_RHS_ROW_MISMATCH, LOC,
                "A has " + to_string(A.n_rows) + " rows, b has " +
                    to_string(b.n_elem));
    return false;
  }
  return true;
}

//
// checkGradient logs an error when the 1-D Gradient needed for du/dn
// along an axis cannot be built. These are the Gradient's own checks,
// repeated here because its error stack cannot be copied onto bc.
//
bool checkGradient(u16 k, const Axis &ax, BC &bc) {
  if (!isValidOrder(k)) {
    bc.logBCErr(MOLE_ERR_OP_INVALID_ORDER, LOC, "k = " + to_string(k));
    return false;
  }
  const size_t required = 2 * static_cast<size_t>(k);
  if (ax.cells < required) {
    bc.logBCErr(MOLE_ERR_OP_INSUFFICIENT_CELLS, LOC,
                ax.name + " = " + to_string(ax.cells) + ", requires >= " +
                    to_string(required) + " for k = " + to_string(k));
    return false;
  }
  return true;
}

// ============================================================================
// Boundary matrices
// ============================================================================

//
// axisGradient builds the 1-D Gradient along one axis. The Gradient
// is built from a grid, so the axis is described to it as a 1-D
// uniform grid with the same cells and spacing. k and the cell count
// were checked before, so a failure here is an allocation error. In
// that case an empty matrix is returned.
//
sp_mat axisGradient(u16 k, const Axis &ax, BC &bc) {
  gridParams1D p;
  p.topology = 'u';
  p.m = ax.cells;
  p.dx = ax.h;

  const Gradient G(k, grid1D(p));
  if (G.hasOpErrors())
    bc.logBCErr(MOLE_ERR_FAILED_ARRAY_ALLOC, LOC, "Gradient along " + ax.name);
  return G.getMatrix();
}

//
// sideMatrix1D builds the matrix of one side along its own axis. Its
// only nonzero row is the row of the boundary point, which holds
// alpha*u + beta*du/dn. The first row of G is du/dx at the lower end
// and the last row is du/dx at the upper end. The outward normal
// points to -x at the lower end, hence the sign.
//
// G is read only when beta is nonzero.
//
sp_mat sideMatrix1D(Real alpha, Real beta, bool lower, size_t points,
                    const sp_mat &G) {
  const size_t row = lower ? 0 : points - 1;
  sp_mat S(points, points);
  if (beta != 0.0) {
    const Real normal = lower ? -1.0 : 1.0;
    S.row(row) = normal * beta * G.row(lower ? 0 : G.n_rows - 1);
  }
  if (alpha != 0.0)
    S(row, row) += alpha;
  return S;
}

//
// expandSide extends the 1-D matrix of a side on axis `axis` to all
// the points of the grid, with Kronecker products. x varies fastest,
// so it is the last factor: side = Z kron Y kron X.
//
// A corner or edge point lies on more than one side but takes only
// one condition. It goes to the side on the later axis, as in legacy
// addScalarBC: in the identity of a later axis the two boundary
// points are set to zero, which leaves them to that axis. A periodic
// axis has no boundary points, so its identity is complete.
//
sp_mat expandSide(const sp_mat &side1D, size_t axis, const vector<Axis> &axes) {
  sp_mat S = speye(1, 1);
  for (size_t a = axes.size(); a-- > 0;) {
    if (a == axis) {
      S = kron(S, side1D);
      continue;
    }
    const size_t pts = axes[a].points();
    sp_mat I = speye(pts, pts);
    if (a > axis && !axes[a].periodic) {
      I(0, 0) = 0.0;
      I(pts - 1, pts - 1) = 0.0;
    }
    S = kron(S, I);
  }
  return S;
}

//
// nonzeroRows returns the rows of S that have entries, in increasing
// order. For a side these are the rows of its boundary points.
//
uvec nonzeroRows(const sp_mat &S) {
  uvec rows(S.n_nonzero);
  uword count = 0;
  for (sp_mat::const_iterator it = S.begin(); it != S.end(); ++it)
    rows(count++) = it.row();
  return unique(rows);
}

// ============================================================================
// Application, common to 1D, 2D and 3D
// ============================================================================

//
// gridAxes collects the grid values stored in bc, one Axis per
// dimension.
//
vector<Axis> gridAxes(const BC &bc) {
  static const char *names[] = {"m", "n", "o"};
  vector<Axis> axes;
  for (size_t a = 0; a < bc.numSides() / 2; ++a) {
    axes.push_back(
        {names[a], bc.getCells(a), bc.getSpacing(a), bc.isPeriodicSide(2 * a)});
  }
  return axes;
}

//
// applySides builds the boundary rows of every non-periodic side and
// puts them in place of the rows of A and b.
//
// No row belongs to two sides (see expandSide), so the rows of all
// sides are replaced in one step. A and b are modified last, once
// nothing can fail, so an error leaves both untouched.
//
void applySides(sp_mat &A, vec &b, u16 k, BC &bc, const BCValues &values) {
  const vector<Axis> axes = gridAxes(bc);
  const vector<Real> &alpha = bc.getAlpha();
  const vector<Real> &beta = bc.getBeta();
  const size_t N = A.n_rows;

  // boundary rows of all sides
  sp_mat Abc(N, N);
  // 0 on the rows to replace, 1 elsewhere
  vec keep(N, fill::ones);
  // row indices of each side
  vector<uvec> rows(bc.numSides());

  for (size_t a = 0; a < axes.size(); ++a) {
    if (axes[a].periodic)
      continue;

    sp_mat G;
    if (beta[2 * a] != 0.0 || beta[2 * a + 1] != 0.0) {
      if (!checkGradient(k, axes[a], bc))
        return;
      G = axisGradient(k, axes[a], bc);
      if (bc.hasBCErrors())
        return;
    }

    // sides 2a and 2a+1 are the lower and upper ends of axis a
    for (size_t s = 2 * a; s <= 2 * a + 1; ++s) {
      const sp_mat side1D =
          sideMatrix1D(alpha[s], beta[s], s == 2 * a, axes[a].points(), G);
      const sp_mat S = expandSide(side1D, a, axes);
      rows[s] = nonzeroRows(S);
      Abc += S;
      keep(rows[s]).zeros();
    }
  }

  // K*A clears the boundary rows of A
  sp_mat K = speye(N, N);
  K.diag() = keep;
  sp_mat Anew = K * A + Abc;

  A = std::move(Anew);
  for (size_t s = 0; s < rows.size(); ++s) {
    if (axes[s / 2].periodic)
      continue;
    const vec &v = values.getValues()[s].data_;
    for (uword i = 0; i < rows[s].n_elem; ++i)
      b(rows[s](i)) = i < v.n_elem ? v(i) : 0.0;
  }
}

// NOLINTNEXTLINE(whitespace/comments)
} // namespace

//
// addScalarBC runs the checks in the order documented in
// addscalarbc.h and applies the conditions when they all pass. The
// grid was already checked when bc and values were built.
//
void addScalarBC(sp_mat &A, vec &b, u16 k, BC &bc, const BCValues &values) {
  if (bc.hasBCErrors() || values.hasBCErrors()) {
    bc.logBCErr(MOLE_ERR_BC_NOT_APPLIED, LOC,
                bc.hasBCErrors() ? "errors in BC" : "errors in BCValues");
    return;
  }
  if (bc.getTopology() != 'u') {
    bc.logBCErr(MOLE_ERR_BC_UNSUPPORTED_TOPOLOGY, LOC,
                string("topology = '") + bc.getTopology() + "'");
    return;
  }
  if (values.numSides() != bc.numSides()) {
    bc.logBCErr(MOLE_ERR_BC_WRONG_SIDE_COUNT, LOC,
                "BC has " + to_string(bc.numSides()) + " sides, BCValues has " +
                    to_string(values.numSides()));
    return;
  }
  if (!checkSystem(A, b, bc))
    return;

  try {
    applySides(A, b, k, bc, values);
  } catch (std::bad_alloc &e) {
    bc.logBCErr(MOLE_ERR_FAILED_ARRAY_ALLOC, LOC,
                "boundary matrices, " + to_string(A.n_rows) + " rows");
  }
}
