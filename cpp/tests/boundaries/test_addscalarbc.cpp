/*
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Copyright (c) 2008-2024 San Diego State University Research Foundation
 * (SDSURF).
 * See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
 */

// Tests for addScalarBC with the MOLE 2.0 boundary condition objects
// (BC and BCValues).
//
// The cases, problem sizes, boundary data and checks are those of the
// legacy test (tests/old_version/test_addscalarbc.cpp). Only the
// periodic case is set up differently: periodicity now comes from the
// grid, not from zero coefficients.
#include <cmath>
#include <vector>

#include "addscalarbc.h"
#include "laplacian.h"
#include "mole_test.h"

// ------------------------------------------------------------------
// Helpers
// ------------------------------------------------------------------

namespace {

constexpr Real TOL = 1e-10;

// order of accuracy used by every case
constexpr u16 K = 2;

grid1D makeGrid1D(size_t m, Real dx, bool periodic = false) {
  gridParams1D p;
  p.topology = 'u';
  p.m = m;
  p.dx = dx;
  p.bc_isPeriodic = periodic;
  return grid1D(p);
}

grid2D makeGrid2D(size_t m, size_t n, Real dx, Real dy) {
  gridParams2D p;
  p.topology = 'u';
  p.m = m;
  p.n = n;
  p.dx = dx;
  p.dy = dy;
  return grid2D(p);
}

grid3D makeGrid3D(size_t m, size_t n, size_t o, Real dx, Real dy, Real dz) {
  gridParams3D p;
  p.topology = 'u';
  p.m = m;
  p.n = n;
  p.o = o;
  p.dx = dx;
  p.dy = dy;
  p.dz = dz;
  return grid3D(p);
}

// 1D boundary values: one per end
vector<array1D> ends(Real left, Real right) {
  return {array1D(1, left), array1D(1, right)};
}

// True when row r of A is the identity row: 1 on the diagonal and 0
// elsewhere. This is what a Dirichlet condition with alpha = 1 gives.
bool isIdentityRow(const sp_mat &A, uword r) {
  for (uword c = 0; c < A.n_cols; ++c) {
    const Real expected = (c == r) ? 1.0 : 0.0;
    if (std::abs(A(r, c) - expected) > TOL)
      return false;
  }
  return true;
}

// The system before and after addScalarBC: A0 is the Laplacian of the
// grid and b0 is all ones.
struct System {
  sp_mat A0;
  vec b0;
  sp_mat A;
  vec b;

  bool matrixChanged() const { return norm(A - A0, "fro") > 0.0; }
  bool rhsChanged() const { return norm(b - b0) > 0.0; }
};

// Builds the Laplacian system on g and applies the conditions to it.
// The test case stops here if any object reports errors.
template <typename GridT>
System applyBC(const GridT &g, const vector<Real> &alpha,
               const vector<Real> &beta, const vector<array1D> &v) {
  const Laplacian L(K, g);
  REQUIRE(!L.hasOpErrors());

  BC bc(alpha, beta, g);
  const BCValues values(v, g);
  REQUIRE(!bc.hasBCErrors());
  REQUIRE(!values.hasBCErrors());

  System s;
  s.A0 = L.getMatrix();
  s.b0 = vec(s.A0.n_rows, fill::ones);
  s.A = s.A0;
  s.b = s.b0;
  addScalarBC(s.A, s.b, K, bc, values);
  REQUIRE(!bc.hasBCErrors());
  return s;
}

// NOLINTNEXTLINE(whitespace/comments)
} // namespace

// ------------------------------------------------------------------
// 1D
// ------------------------------------------------------------------

TEST_CASE("addScalarBC 1D: Dirichlet at both ends") {
  const size_t m = 10;
  const System s =
      applyBC(makeGrid1D(m, 0.1), {1.0, 1.0}, {0.0, 0.0}, ends(1.0, 0.0));

  CHECK(std::abs(s.b(0) - 1.0) < TOL);
  CHECK(std::abs(s.b(m + 1) - 0.0) < TOL);
  CHECK(s.matrixChanged());
  CHECK(isIdentityRow(s.A, 0));
  CHECK(isIdentityRow(s.A, m + 1));
}

TEST_CASE("addScalarBC 1D: Neumann at both ends") {
  const size_t m = 10;
  const System s =
      applyBC(makeGrid1D(m, 0.1), {0.0, 0.0}, {1.0, 1.0}, ends(0.0, 0.0));

  CHECK(s.matrixChanged());
  CHECK(std::abs(s.b(0) - 0.0) < TOL);
  CHECK(std::abs(s.b(m + 1) - 0.0) < TOL);
  CHECK(!isIdentityRow(s.A, 0));
  CHECK(!isIdentityRow(s.A, m + 1));
}

TEST_CASE("addScalarBC 1D: Dirichlet left, Neumann right") {
  const size_t m = 10;
  const System s =
      applyBC(makeGrid1D(m, 0.1), {1.0, 0.0}, {0.0, 1.0}, ends(2.0, 0.5));

  CHECK(s.matrixChanged());
  CHECK(std::abs(s.b(0) - 2.0) < TOL);
  CHECK(std::abs(s.b(m + 1) - 0.5) < TOL);
  CHECK(isIdentityRow(s.A, 0));
  CHECK(!isIdentityRow(s.A, m + 1));
}

TEST_CASE("addScalarBC 1D: Neumann left, Dirichlet right") {
  const size_t m = 10;
  const System s =
      applyBC(makeGrid1D(m, 0.1), {0.0, 1.0}, {1.0, 0.0}, ends(0.0, -1.0));

  CHECK(s.matrixChanged());
  CHECK(std::abs(s.b(0) - 0.0) < TOL);
  CHECK(std::abs(s.b(m + 1) + 1.0) < TOL);
  CHECK(isIdentityRow(s.A, m + 1));
  CHECK(!isIdentityRow(s.A, 0));
}

TEST_CASE("addScalarBC 1D: Robin at both ends") {
  const size_t m = 10;
  const System s =
      applyBC(makeGrid1D(m, 0.1), {2.0, 3.0}, {1.0, 4.0}, ends(1.5, -0.25));

  CHECK(s.matrixChanged());
  CHECK(std::abs(s.b(0) - 1.5) < TOL);
  CHECK(std::abs(s.b(m + 1) + 0.25) < TOL);
  CHECK(!isIdentityRow(s.A, 0));
  CHECK(!isIdentityRow(s.A, m + 1));
}

// A periodic grid has no boundary, so A and b stay as they were. The
// system has m unknowns, not m+2.
TEST_CASE("addScalarBC 1D: periodic grid leaves A and b unchanged") {
  const size_t m = 10;
  const System s =
      applyBC(makeGrid1D(m, 0.1, true), {0.0, 0.0}, {0.0, 0.0}, ends(0.0, 0.0));

  CHECK(s.A.n_rows == m);
  CHECK(norm(s.A - s.A0, "fro") < TOL);
  CHECK(norm(s.b - s.b0) < TOL);
}

// ------------------------------------------------------------------
// 2D. Sides: left, right, bottom, top
// ------------------------------------------------------------------

TEST_CASE("addScalarBC 2D: Dirichlet on all sides") {
  const size_t m = 8;
  const size_t n = 7;
  const System s = applyBC(makeGrid2D(m, n, 0.1, 0.2), {1.0, 1.0, 1.0, 1.0},
                           {0.0, 0.0, 0.0, 0.0},
                           {array1D(n + 2, 1.0), array1D(n + 2, 2.0),
                            array1D(m + 2, 3.0), array1D(m + 2, 4.0)});

  CHECK(s.matrixChanged());
  CHECK(s.rhsChanged());
}

TEST_CASE("addScalarBC 2D: Neumann on all sides") {
  const size_t m = 8;
  const size_t n = 7;
  const System s = applyBC(makeGrid2D(m, n, 0.1, 0.2), {0.0, 0.0, 0.0, 0.0},
                           {1.0, 1.0, 1.0, 1.0},
                           {array1D(n + 2, 0.0), array1D(n + 2, 0.0),
                            array1D(m + 2, 0.0), array1D(m + 2, 0.0)});

  CHECK(s.matrixChanged());
  CHECK(s.rhsChanged());
}

TEST_CASE("addScalarBC 2D: Dirichlet left/right, Neumann bottom/top") {
  const size_t m = 10;
  const size_t n = 10;
  const System s = applyBC(makeGrid2D(m, n, 0.1, 0.1), {1.0, 1.0, 0.0, 0.0},
                           {0.0, 0.0, 1.0, 1.0},
                           {array1D(n + 2, 1.0), array1D(n + 2, 0.0),
                            array1D(m + 2, 0.0), array1D(m + 2, 0.0)});

  CHECK(s.matrixChanged());
  CHECK(s.rhsChanged());
}

// ------------------------------------------------------------------
// 3D. Sides: left, right, bottom, top, front, back
// ------------------------------------------------------------------

TEST_CASE("addScalarBC 3D: Dirichlet on all sides") {
  const size_t m = 6;
  const size_t n = 6;
  const size_t o = 6;
  const System s = applyBC(
      makeGrid3D(m, n, o, 0.1, 0.1, 0.1), {1.0, 1.0, 1.0, 1.0, 1.0, 1.0},
      {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
      {array1D((n + 2) * (o + 2), 1.0), array1D((n + 2) * (o + 2), 0.0),
       array1D((m + 2) * (o + 2), 0.0), array1D((m + 2) * (o + 2), 0.0),
       array1D((m + 2) * (n + 2), 0.0), array1D((m + 2) * (n + 2), 0.0)});

  CHECK(s.matrixChanged());
  CHECK(s.rhsChanged());
}

TEST_CASE("addScalarBC 3D: Neumann on all sides") {
  const size_t m = 6;
  const size_t n = 6;
  const size_t o = 6;
  const System s = applyBC(
      makeGrid3D(m, n, o, 0.1, 0.1, 0.1), {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
      {1.0, 1.0, 1.0, 1.0, 1.0, 1.0},
      {array1D((n + 2) * (o + 2), 0.0), array1D((n + 2) * (o + 2), 0.0),
       array1D((m + 2) * (o + 2), 0.0), array1D((m + 2) * (o + 2), 0.0),
       array1D((m + 2) * (n + 2), 0.0), array1D((m + 2) * (n + 2), 0.0)});

  CHECK(s.matrixChanged());
  CHECK(s.rhsChanged());
}

TEST_CASE("addScalarBC 3D: Dirichlet left/right, Neumann elsewhere") {
  const size_t m = 6;
  const size_t n = 6;
  const size_t o = 6;
  const System s = applyBC(
      makeGrid3D(m, n, o, 0.1, 0.1, 0.1), {1.0, 1.0, 0.0, 0.0, 0.0, 0.0},
      {0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
      {array1D((n + 2) * (o + 2), 1.0), array1D((n + 2) * (o + 2), 2.0),
       array1D((m + 2) * (o + 2), 0.0), array1D((m + 2) * (o + 2), 0.0),
       array1D((m + 2) * (n + 2), 0.0), array1D((m + 2) * (n + 2), 0.0)});

  CHECK(s.matrixChanged());
  CHECK(s.rhsChanged());
}

MOLE_TEST_MAIN()
