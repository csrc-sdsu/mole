/*
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Copyright (c) 2008-2024 San Diego State University Research
 * Foundation (SDSURF).
 * See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html
 * for details.
 */

/*
 * @file MOLE_bcs.cpp
 *
 * @brief Boundary condition objects for MOLE 2.0 grids.
 *
 * @date 2026/12/11
 *
 */
#include "MOLE_bcs.h"

#include <cmath>

// ============================================================================
// bcBase: construction from a grid
// ============================================================================

//
// The base constructors copy the grid values that addScalarBC needs:
// the dimension, the topology, and the cell count, spacing and
// periodic flag of each axis. The grid itself and its coordinates are
// not stored. Each concrete grid type keeps these values in its own
// parameter struct, which is why there is one constructor per grid
// type.
//
bcBase::bcBase(const grid1D &g) : dim_(1), topology_(g.grid.topology) {
  cells_[0] = g.grid.m;
  spacing_[0] = g.grid.dx;
  periodic_[0] = g.grid.bc_isPeriodic;
}

bcBase::bcBase(const grid2D &g) : dim_(2), topology_(g.grid.topology) {
  cells_[0] = g.grid.m;
  cells_[1] = g.grid.n;
  spacing_[0] = g.grid.dx;
  spacing_[1] = g.grid.dy;
  periodic_[0] = g.grid.bc_isPeriodic[0];
  periodic_[1] = g.grid.bc_isPeriodic[1];
}

bcBase::bcBase(const grid3D &g) : dim_(3), topology_(g.grid.topology) {
  cells_[0] = g.grid.m;
  cells_[1] = g.grid.n;
  cells_[2] = g.grid.o;
  spacing_[0] = g.grid.dx;
  spacing_[1] = g.grid.dy;
  spacing_[2] = g.grid.dz;
  periodic_[0] = g.grid.bc_isPeriodic[0];
  periodic_[1] = g.grid.bc_isPeriodic[1];
  periodic_[2] = g.grid.bc_isPeriodic[2];
}

// ============================================================================
// bcBase: sides
// ============================================================================

size_t bcBase::numSides() const { return 2 * dim_; }

//
// Sides come in pairs per axis (left/right on x, bottom/top on y,
// front/back on z), so side s lies on axis s/2. An index past the
// last side is reported as not periodic; callers check the side
// count first.
//
bool bcBase::isPeriodicSide(size_t side) const {
  return side < numSides() && periodic_[side / 2];
}

char bcBase::getTopology() const { return topology_; }

size_t bcBase::getCells(size_t axis) const { return cells_[axis]; }

Real bcBase::getSpacing(size_t axis) const { return spacing_[axis]; }

string bcBase::sideName(size_t side) {
  static const char *names[] = {"left", "right", "bottom",
                                "top",  "front", "back"};
  return side < 6 ? names[side] : "side " + to_string(side);
}

// ============================================================================
// bcBase: construction checks
// ============================================================================

//
// isValidatedGrid() is false while the grid still carries
// MOLE_ERR_GRID_UNCHECKED (never validated) or carries
// MOLE_ERR_GRID_FLAGGED_W_ERRS (validated, errors found). Either way
// the BC cannot be built: the grid's errors are copied so the user
// sees the cause on the BC error stack, followed by the BC error.
//
bool bcBase::checkGrid(const gridBase &g, const string &loc) {
  if (!g.isValidatedGrid()) {
    copyGridErrs(g);
    logBCErr(MOLE_ERR_BC_GRID_HAS_ERRORS, loc, "");
    return false;
  }
  return true;
}

bool bcBase::checkSideCount(size_t count, const string &name,
                            const string &loc) {
  if (count != numSides()) {
    logBCErr(MOLE_ERR_BC_WRONG_SIDE_COUNT, loc,
             name + " has " + to_string(count) + " sides, expected " +
                 to_string(numSides()));
    return false;
  }
  return true;
}

// ============================================================================
// bcBase: error handling
// ============================================================================

void bcBase::logBCErr(size_t errCode, string errLoc, string errParm) {
  // MOLE error codes are stored as int (MOLE_Errors::errCode)
  MOLEerr_log(b_errs, static_cast<int>(errCode), errLoc, errParm);
}

bool bcBase::hasBCErrors() const { return MOLEerr_haserrors(b_errs); }

void bcBase::printBCErrors() const { MOLEerr_print(b_errs); }

void bcBase::print_ErrorLog() const { MOLEerr_print(b_errs); }

//
// write_ErrorLog writes the errors to a file whose name starts with
// MOLEBCErrors and includes a timestamp.
//
void bcBase::write_ErrorLog() {
  string fn = "MOLEBCErrors";
  MOLEerr_dumpErrLog(b_errs, fn);
}

//
// copyGridErrs appends the grid's errors, in their original order,
// to the BC error stack.
//
void bcBase::copyGridErrs(const gridBase &grid) {
  grid.addGridErrs2Stack(b_errs);
}

void bcBase::applyDebugMode(size_t debug_mode) const {
  MOLEerr_applyDebugMode(b_errs, debug_mode);
}

// ============================================================================
// BC: boundary coefficients
// ============================================================================

BC::BC(const vector<Real> &alpha, const vector<Real> &beta, const grid1D &g)
    : bcBase(g) {
  build(alpha, beta, g);
}

BC::BC(const vector<Real> &alpha, const vector<Real> &beta, const grid2D &g)
    : bcBase(g) {
  build(alpha, beta, g);
}

BC::BC(const vector<Real> &alpha, const vector<Real> &beta, const grid3D &g)
    : bcBase(g) {
  build(alpha, beta, g);
}

//
// The debug-mode constructors delegate, then apply the mode, so the
// checks are written once.
//
BC::BC(const vector<Real> &alpha, const vector<Real> &beta, const grid1D &g,
       size_t debug_mode)
    : BC(alpha, beta, g) {
  applyDebugMode(debug_mode);
}

BC::BC(const vector<Real> &alpha, const vector<Real> &beta, const grid2D &g,
       size_t debug_mode)
    : BC(alpha, beta, g) {
  applyDebugMode(debug_mode);
}

BC::BC(const vector<Real> &alpha, const vector<Real> &beta, const grid3D &g,
       size_t debug_mode)
    : BC(alpha, beta, g) {
  applyDebugMode(debug_mode);
}

//
// build runs the checks in the order documented in MOLE_bcs.h.
//
// Both side counts are checked before returning, so a call with
// alpha and beta both the wrong length reports both.
//
// A side is incomplete when alpha or beta is not finite (NaN, inf),
// or when both are zero: 0*u + 0*du/dn = v is not a condition.
// Sides on periodic axes are skipped, so whatever was passed there
// is never judged. Every non-periodic side is checked before
// returning, so the user sees all bad sides at once.
//
// The coefficients are stored only when no error was logged, which
// is what makes getAlpha()/getBeta() empty after a failure.
//
void BC::build(const vector<Real> &alpha, const vector<Real> &beta,
               const gridBase &g) {
  const string loc = "BC(alpha, beta, grid)";

  if (!checkGrid(g, loc))
    return;

  const bool alphaOk = checkSideCount(alpha.size(), "alpha", loc);
  const bool betaOk = checkSideCount(beta.size(), "beta", loc);
  if (!alphaOk || !betaOk)
    return;

  for (size_t s = 0; s < numSides(); ++s) {
    if (isPeriodicSide(s))
      continue;
    const Real a = alpha[s];
    const Real b = beta[s];
    if (!std::isfinite(a) || !std::isfinite(b) || (a == 0.0 && b == 0.0)) {
      logBCErr(MOLE_ERR_BC_INCOMPLETE_SIDE, loc,
               sideName(s) + ": alpha = " + to_string(a) +
                   ", beta = " + to_string(b));
    }
  }
  if (hasBCErrors())
    return;

  alpha_ = alpha;
  beta_ = beta;
}

const vector<Real> &BC::getAlpha() const { return alpha_; }

const vector<Real> &BC::getBeta() const { return beta_; }

// ============================================================================
// BCValues: boundary values
// ============================================================================

BCValues::BCValues(const vector<array1D> &v, const grid1D &g) : bcBase(g) {
  build(v, g);
}

BCValues::BCValues(const vector<array1D> &v, const grid2D &g) : bcBase(g) {
  build(v, g);
}

BCValues::BCValues(const vector<array1D> &v, const grid3D &g) : bcBase(g) {
  build(v, g);
}

BCValues::BCValues(const vector<array1D> &v, const grid1D &g, size_t debug_mode)
    : BCValues(v, g) {
  applyDebugMode(debug_mode);
}

BCValues::BCValues(const vector<array1D> &v, const grid2D &g, size_t debug_mode)
    : BCValues(v, g) {
  applyDebugMode(debug_mode);
}

BCValues::BCValues(const vector<array1D> &v, const grid3D &g, size_t debug_mode)
    : BCValues(v, g) {
  applyDebugMode(debug_mode);
}

//
// build checks the grid and the side count, the same checks legacy
// addScalarBC made on v (v.size() == 2*dim).
//
// The per-side value count is deliberately not checked, matching
// legacy: addScalarBC writes min(rows, values) entries and skips an
// empty side. A per-side check is planned (see sideValueCount in the
// BC design notes) once the first version is working.
//
// The input arrays may already carry errors of their own (e.g. a
// failed allocation). Those are moved onto the BC error stack for
// non-periodic sides; periodic sides are never read, so their
// arrays are not inspected. The draining works on the stored copy,
// so the caller's arrays are left unchanged.
//
void BCValues::build(const vector<array1D> &v, const gridBase &g) {
  const string loc = "BCValues(v, grid)";

  if (!checkGrid(g, loc))
    return;
  if (!checkSideCount(v.size(), "v", loc))
    return;

  v_ = v;
  for (size_t s = 0; s < numSides(); ++s) {
    if (isPeriodicSide(s))
      continue;
    drainArrayErrors(v_[s]);
  }
  if (hasBCErrors())
    v_.clear();
}

const vector<array1D> &BCValues::getValues() const { return v_; }
