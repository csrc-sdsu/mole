/*
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Copyright (c) 2008-2024 San Diego State University Research Foundation
 * (SDSURF).
 * See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
 */

/*
 * @file MOLE_bcs.h
 *
 * @brief Boundary condition objects for MOLE 2.0 grids.
 *
 * @date 2026/12/11
 *
 */

#ifndef CPP_SRC_INCLUDE_MOLE_BCS_H_
#define CPP_SRC_INCLUDE_MOLE_BCS_H_

#include <stack>
#include <string>
#include <vector>

#include "MOLE_grids.h"

// ----------------------------------------------------------------//
//
//               BOUNDARY CONDITIONS IN MOLE 2.0
//
// A scalar boundary condition is given in two parts, as in legacy
// addScalarBC:
//
//   BC        the coefficients (left-hand side): one alpha and one
//             beta per side
//   BCValues  the values (right-hand side): one array v per side
//
// On each side the condition is
//
//      alpha*u + beta*du/dn = v,     n = outward normal
//
//   alpha = 1, beta = 0   Dirichlet   u = v
//   alpha = 0, beta = 1   Neumann     du/dn = v
//   both nonzero          Robin
//
// Different conditions on different sides (mixed) need nothing
// special: each side has its own alpha and beta.
//
// Both objects are built from a grid that already exists. The grid
// is read during construction only. The objects keep the few grid
// values that addScalarBC needs (dimension, topology, and the cell
// count, spacing and periodic flag of each axis), not the grid
// itself. The grid does not need to outlive them, and addScalarBC
// does not take it as an argument.
//
// ----------------------------------------------------------------//

// ----------------------------------------------------------------//
//
//               SIDES
//
// Sides are always passed in this order:
//
//   1D: left, right
//   2D: left, right, bottom, top
//   3D: left, right, bottom, top, front, back
//
// so a grid of dimension dim has 2*dim sides. Left/right are the
// ends of the x axis, bottom/top of y, front/back of z: side s lies
// on axis s/2.
//
// Periodic axes. A periodic axis has no boundary. Its two sides keep
// a slot in alpha, beta and v (so the side order never changes), but
// whatever is passed there is never checked or read. Pass anything,
// for example 0.0. Periodicity comes from the grid's bc_isPeriodic
// flags, never from alpha and beta: zero is a valid coefficient.
//
// ----------------------------------------------------------------//
constexpr size_t BC_LEFT = 0;
constexpr size_t BC_RIGHT = 1;
constexpr size_t BC_BOTTOM = 2;
constexpr size_t BC_TOP = 3;
constexpr size_t BC_FRONT = 4;
constexpr size_t BC_BACK = 5;

// ----------------------------------------------------------------//
//
//               MOLE BOUNDARY BASE CLASS
//
// bcBase holds what BC and BCValues share: the boundary error stack,
// the values copied from the grid, and the checks both constructors
// run. It is not built directly by users.
//
// ----------------------------------------------------------------//
class bcBase {
  // NOLINTNEXTLINE(whitespace/indent)
protected:
  // boundary error stack
  stack<MOLE_Errors> b_errs;
  // grid dimension: 1, 2 or 3
  size_t dim_ = 0;
  // 'u'=uniform, 'c'=curvilinear, 'n'=non-uniform
  char topology_ = 'u';
  // per axis: x, y, z
  size_t cells_[3] = {0, 0, 0};
  Real spacing_[3] = {0.0, 0.0, 0.0};
  bool periodic_[3] = {false, false, false};

  // copy the values above from the grid
  explicit bcBase(const grid1D &g);
  explicit bcBase(const grid2D &g);
  explicit bcBase(const grid3D &g);

  // Returns true when the grid has been validated without errors.
  // Otherwise copies the grid's errors onto the BC error stack,
  // logs MOLE_ERR_BC_GRID_HAS_ERRORS and returns false.
  bool checkGrid(const gridBase &g, const string &loc);

  // Returns true when count == numSides(). Otherwise logs
  // MOLE_ERR_BC_WRONG_SIDE_COUNT and returns false.
  bool checkSideCount(size_t count, const string &name, const string &loc);

  // applies a MOLE debug mode to the BC error stack
  void applyDebugMode(size_t debug_mode) const;

  // moves the errors logged on a MOLE array onto the BC error stack
  template <typename ArrayT>
  // NOLINTNEXTLINE(runtime/references)
  void drainArrayErrors(ArrayT &a) {
    while (a.hasArrayErrors()) {
      int errCode;
      string location, msgparam;
      a.read_ErrorLog(errCode, location, msgparam);
      logBCErr(errCode, location, msgparam);
    }
  }

  // NOLINTNEXTLINE(whitespace/indent)
public:
  virtual ~bcBase() = default;

  // number of sides: 2 in 1D, 4 in 2D, 6 in 3D
  size_t numSides() const;

  // true when the side lies on a periodic axis, i.e. it is not a
  // boundary and its entries are not read
  bool isPeriodicSide(size_t side) const;

  // Grid values copied at construction. axis is 0 for x, 1 for y
  // and 2 for z, and must be less than the grid's dimension. The
  // spacing is meaningful on uniform grids only.
  char getTopology() const;
  size_t getCells(size_t axis) const;
  Real getSpacing(size_t axis) const;

  // side name used in error messages: "left", "right", ...
  static string sideName(size_t side);

  // Error handling. Constructors do not stop the program on bad
  // input: they log errors here. Check hasBCErrors() after
  // building a BC or BCValues and before using it.
  void logBCErr(size_t errCode, string errLoc, string errParm);
  bool hasBCErrors() const;
  void printBCErrors() const;
  void print_ErrorLog() const;
  void write_ErrorLog();
  void copyGridErrs(const gridBase &grid);
};

/**
 * @brief Boundary coefficients (left-hand side): one alpha and one
 * beta per side.
 *
 * Construction checks, in order:
 *   1. the grid has been validated without errors (if not, the
 *      grid's errors are copied onto the BC error stack and
 *      construction stops);
 *   2. alpha and beta each have one entry per side (2*dim);
 *   3. on every non-periodic side, alpha and beta are finite and not
 *      both zero.
 * Step 3 reports every bad side, not just the first one.
 *
 * getAlpha() and getBeta() return the coefficients only when
 * hasBCErrors() is false; after any failure they are empty.
 *
 * The grid's topology is not checked here: addScalarBC checks it,
 * because addScalarBC is the function limited to uniform grids.
 *
 * Usage (1D, Dirichlet at both ends):
 * @code
 *   grid1D g1(p);
 *   BC B1({1.0, 1.0}, {0.0, 0.0}, g1);
 *   if (B1.hasBCErrors())
 *       B1.printBCErrors();
 * @endcode
 *
 * Usage (2D, periodic in x, Neumann at bottom, Dirichlet at top):
 * @code
 *   grid2D g2(p);   // p.bc_isPeriodic = {true, false}
 *   //         left right bottom top
 *   BC B2({0.0, 0.0, 0.0, 1.0},
 *         {0.0, 0.0, 1.0, 0.0}, g2);  // left/right are not read
 * @endcode
 */
class BC : public bcBase {
  // NOLINTNEXTLINE(whitespace/indent)
public:
  /**
   * @param alpha One coefficient per side, 2*dim entries.
   * @param beta  One coefficient per side, 2*dim entries.
   * @param g     Grid the conditions belong to.
   */
  BC(const vector<Real> &alpha, const vector<Real> &beta, const grid1D &g);
  BC(const vector<Real> &alpha, const vector<Real> &beta, const grid2D &g);
  BC(const vector<Real> &alpha, const vector<Real> &beta, const grid3D &g);

  /// @brief Like BC(alpha, beta, g), then applies a MOLE debug mode.
  BC(const vector<Real> &alpha, const vector<Real> &beta, const grid1D &g,
     size_t debug_mode);
  BC(const vector<Real> &alpha, const vector<Real> &beta, const grid2D &g,
     size_t debug_mode);
  BC(const vector<Real> &alpha, const vector<Real> &beta, const grid3D &g,
     size_t debug_mode);

  // Coefficients per side, in side order. Entries for periodic
  // sides are kept as passed and must not be read
  // (see isPeriodicSide).
  const vector<Real> &getAlpha() const;
  const vector<Real> &getBeta() const;

  // NOLINTNEXTLINE(whitespace/indent)
private:
  vector<Real> alpha_;
  vector<Real> beta_;

  void build(const vector<Real> &alpha, const vector<Real> &beta,
             const gridBase &g);
};

/**
 * @brief Boundary values (right-hand side): the v of each side.
 *
 * v holds one array per side, in side order. Each array holds the
 * values for that side's boundary points, in the row order legacy
 * addScalarBC uses (x fastest). In 1D each side has one value.
 *
 * Construction checks, in order:
 *   1. the grid has been validated without errors (if not, the
 *      grid's errors are copied onto the BC error stack and
 *      construction stops);
 *   2. v has one array per side (2*dim).
 * Errors already logged on an input array are moved onto the BC
 * error stack. As in legacy addScalarBC, the number of values on
 * each side is not checked here.
 *
 * getValues() returns the values only when hasBCErrors() is false;
 * after any failure it is empty.
 *
 * Usage (1D, u(0) = 0 and u(1) = 1):
 * @code
 *   BCValues V1({array1D(1, 0.0), array1D(1, 1.0)}, g1);
 *   if (V1.hasBCErrors())
 *       V1.printBCErrors();
 * @endcode
 */
class BCValues : public bcBase {
  // NOLINTNEXTLINE(whitespace/indent)
public:
  /**
   * @param v One array per side, 2*dim entries.
   * @param g Grid the values belong to.
   */
  BCValues(const vector<array1D> &v, const grid1D &g);
  BCValues(const vector<array1D> &v, const grid2D &g);
  BCValues(const vector<array1D> &v, const grid3D &g);

  /// @brief Like BCValues(v, g), then applies a MOLE debug mode.
  BCValues(const vector<array1D> &v, const grid1D &g, size_t debug_mode);
  BCValues(const vector<array1D> &v, const grid2D &g, size_t debug_mode);
  BCValues(const vector<array1D> &v, const grid3D &g, size_t debug_mode);

  // Values per side, in side order. Entries for periodic sides are
  // kept as passed and must not be read (see isPeriodicSide).
  const vector<array1D> &getValues() const;

  // NOLINTNEXTLINE(whitespace/indent)
private:
  vector<array1D> v_;

  void build(const vector<array1D> &v, const gridBase &g);
};

// NOLINTNEXTLINE(whitespace/comments)
#endif // CPP_SRC_INCLUDE_MOLE_BCS_H_
