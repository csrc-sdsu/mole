/*
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Copyright (c) 2008-2024 San Diego State University Research
 * Foundation (SDSURF).
 * See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html
 * for details.
 */

/*
 * @file MOLE_errors.h
 *
 * @brief Error handling for the MOLE library.
 *
 * @date 2026/06/24
 *
 */
#ifndef CPP_SRC_INCLUDE_MOLE_ERRORS_H_
#define CPP_SRC_INCLUDE_MOLE_ERRORS_H_

#include <iostream>
#include <stack>
#include <string>
#include <unordered_map>

// NOLINTNEXTLINE(build/namespaces): the MOLE 2.0 sources rely on it
using namespace std;

// MOLE errors are stored in a stack to allow tracking and
// backtracking of errors. Every error entry contains the error code,
// the location (MOLE function name) where the error occurred, and
// an optional input value that caused the error (this can be a
// concatenation of parameters).

// MOLE debug modes: what happens when an object is built with
// errors. 0 logs only, 1 also prints the log, 2 prints and raises
// SIGTRAP, 3 prints and aborts.
#define DEBUG_DEFAULT_MD 0
#define DEBUG_REPORTS_STDOUT_MD 1
#define DEBUG_AND_SIGTRAP_MD 2
#define DEBUG_AND_ABORT_MD 3

// Predefined error codes for the MOLE library. These codes are used
// to identify specific errors that may occur during the execution
// of MOLE functions. These error symbols are used throughout the
// MOLE library to provide consistent error handling and reporting.
//
// Initialization Errors. 10 - 99 gridBuilder errors
//

// Grid has not been validated
#define MOLE_ERR_GRID_UNCHECKED 11
// Grid flagged with errors
#define MOLE_ERR_GRID_FLAGGED_W_ERRS 12
// Grid is invalid
#define MOLE_ERR_INVALID_GRID_ARGS 13
#define MOLE_ERR_GRID_CONSTRUCTION_FAILED 14
#define MAKE_GRID_INVALID_INPUT_ARGS 15
#define MAKE_GRID_MISSING_ARGS 16
#define MAKE_GRID_UNKNOWN_ATTRIBUTE 17
#define MAKE_GRID_DUPLICATE_ATTRIBUTES 18
//
// Grid definition Errors. Error codes 100-199
//

// Invalid grid dimension
#define MOLE_ERR_INVALID_GRID_DIM 100
// Invalid grid topology
#define MOLE_ERR_INVALID_GRID_TOPOLOGY 101
// Invalid grid spacing
#define MOLE_ERR_INVALID_GRID_SPACING 102
// Invalid grid size
#define MOLE_ERR_INVALID_GRID_SIZE 103
// nodal size mismatch
#define MOLE_ERR_GRID_NODAL_SZ_MISMATCH 104
// center size mismatch
#define MOLE_ERR_GRID_CENTERS_SZ_MISMATCH 105
// faces size mismatch
#define MOLE_ERR_GRID_FACES_SZ_MISMATCH 106
// Invalid input type
#define MOLE_ERR_INVALID_INPUT_TYPE 107
// Array has null pointer
#define MOLE_ERR_ARRAY_HAS_NULL_POINTER 108
// Invalid grid cell count
#define MOLE_ERR_INVALID_CELL_COUNT 109
// invalid array dim
#define MOLE_ERR_INVALID_ISPERIODIC_DIM 110
// invalid array type
#define MOLE_ERR_ISPERIODIC_TYPE 111
// Need nodal coordines
#define MOLE_ERR_INVALID_CURVILINEAR_GRID 112
// 1D Curvilinear invalid
#define MOLE_ERR_INVALID_1D_CURVILINEAR 113
// Need nodal coordines
#define MOLE_ERR_INVALID_NONUNIFORM_GRID 114
// invalid array indexing
#define MOLE_ERR_INVALID_ARRAY_INDEX 115
// invalid user coords
#define MOLE_ERR_INVALID_NODAL_COORDINATES 116
// invalid user coords
#define MOLE_ERR_INVALID_CENTER_COORDINATES 117
// invalid coords
#define MOLE_ERR_INVALID_NORMAL_FACE_COORDS 118

//
// Flat array defition Errors. Error codes 200-299
//

// invalid array sizes
#define MOLE_ERR_INVALID_ARRAY_SIZE 200
// array allocation overflow
#define MOLE_ERR_ARRAY_SIZE_OVERFLOW 201
// array index out of bounds
#define MOLE_ERR_ARRAY_INDEX_OUTBOUNDS 202
// array alloc failed
#define MOLE_ERR_FAILED_ARRAY_ALLOC 203
// array resize failed
#define MOLE_ERR_FAILED_ARRAY_RESIZE 204

//
// MD Operators and Numerical Errors codes 300 - 499
//
#define MOLE_ERR_DIVISION_BY_ZERO 300
#define MOLE_ERR_INF_VALUE 301
#define MOLE_ERR_NAN_VALUE 302
// PROVISIONAL: names, numbers and messages for 303-310 are pending
// sign-off.

// k is not 2, 4, 6 or 8
#define MOLE_ERR_OP_INVALID_ORDER 303
// input grid has errors
#define MOLE_ERR_OP_GRID_HAS_ERRORS 304
// cells < 2k along an axis
#define MOLE_ERR_OP_INSUFFICIENT_CELLS 305
// grid is not uniform
#define MOLE_ERR_OP_UNSUPPORTED_TOPOLOGY 306
// apply() input size wrong
#define MOLE_ERR_OP_INPUT_SIZE_MISMATCH 307
// operator not built from a grid
#define MOLE_ERR_OP_NOT_BUILT 308
// Divergence: cells < 2k+1
#define MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS 309
// Laplacian: cells < 2k+1
#define MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS 310

//
// Utils Errors. Error codes 500 - 599
//

// empty meshgrid input
#define MOLE_ERR_UTILS_INVALID_MESH_SIZE 500
// trapz x, y sizes differ
#define MOLE_ERR_UTILS_SIZE_MISMATCH 501
// spjoin_rows A, B rows differ
#define MOLE_ERR_UTILS_ROW_MISMATCH 502
// spjoin_cols A, B cols differ
#define MOLE_ERR_UTILS_COL_MISMATCH 503
// spsolve_eigen A not square
#define MOLE_ERR_UTILS_NOT_SQUARE 504
// spsolve_eigen A, b rows
#define MOLE_ERR_UTILS_RHS_ROW_MISMATCH 505
// spsolve_eigen A singular
#define MOLE_ERR_UTILS_SINGULAR_MATRIX 506
// trapz needs >= 2 points
#define MOLE_ERR_UTILS_TOO_FEW_POINTS 507

//
// Boundary condition Errors. Error codes 600 - 699
//

// grid not validated or has errors
#define MOLE_ERR_BC_GRID_HAS_ERRORS 600
// addScalarBC: grid not uniform
#define MOLE_ERR_BC_UNSUPPORTED_TOPOLOGY 601
// alpha, beta or v != 2*dim sides
#define MOLE_ERR_BC_WRONG_SIDE_COUNT 602
// alpha/beta not finite or both 0
#define MOLE_ERR_BC_INCOMPLETE_SIDE 603
// addScalarBC: BC objects have errors
#define MOLE_ERR_BC_NOT_APPLIED 604

//
// Dictionary of error codes and their corresponding messages
// for printing error messages in the MOLE library.
//
static unordered_map<int, string> MOLE_errors_messages = {
    // 011
    {MOLE_ERR_GRID_UNCHECKED,
     "Grid has not been validated, call validateGrid() first"},
    // 012
    {MOLE_ERR_GRID_FLAGGED_W_ERRS, "Grid has errors and is flagged as invalid"},
    // 013
    {MOLE_ERR_INVALID_GRID_ARGS,
     "Error(s) in input parameters, resulting MOLE grid is invalid."},
    // 014
    {MOLE_ERR_GRID_CONSTRUCTION_FAILED,
     "Grid construction failed, review the list of errors"},
    // 015
    {MAKE_GRID_INVALID_INPUT_ARGS,
     "Grid attribute value has the wrong type for that attribute"},
    // 016
    {MAKE_GRID_MISSING_ARGS, "A required grid attribute was not supplied"},
    // 017
    {MAKE_GRID_UNKNOWN_ATTRIBUTE,
     "Not a MOLE grid attribute name. Parsing stops here, because "
     "the type of the value following an unknown name is unknown"},
    // 018
    {MAKE_GRID_DUPLICATE_ATTRIBUTES, "Grid attribute supplied more than once"},
    // 100
    {MOLE_ERR_INVALID_GRID_DIM,
     "Invalid grid dimension entered. Valid values are 1, 2, or 3"},
    // 101
    {MOLE_ERR_INVALID_GRID_TOPOLOGY,
     "Invalid grid topology entered. Valid values are 'u'=uniform "
     "or 'c'=curvilinear) or 'n'=non-uniform"},
    // 102
    {MOLE_ERR_INVALID_GRID_SPACING,
     "Grid spacing must be > 0.0 and a valid, finite real number"},
    // 103
    {MOLE_ERR_INVALID_GRID_SIZE, "Grid size must be a natural number > 0"},
    // 104
    {MOLE_ERR_GRID_NODAL_SZ_MISMATCH,
     "Nodal grid coordinates array size mismatch"},
    // 105
    {MOLE_ERR_GRID_CENTERS_SZ_MISMATCH,
     "Center grid coordinates array size mismatch"},
    // 106
    {MOLE_ERR_GRID_FACES_SZ_MISMATCH,
     "Normal faces coordinates array size mismatch"},
    // 107
    {MOLE_ERR_INVALID_INPUT_TYPE, "Invalid input type for input name"},
    // 108
    {MOLE_ERR_ARRAY_HAS_NULL_POINTER,
     "Array has a null pointer. Array allocation may have failed"},
    // 109
    {MOLE_ERR_INVALID_CELL_COUNT, "Non-positive cell count"},
    // 110
    {MOLE_ERR_INVALID_ISPERIODIC_DIM,
     "Wrong size for isPeriodic 1D:(1x1), 2D:(2x1), 3D:(3x1)"},
    // 111
    {MOLE_ERR_ISPERIODIC_TYPE, "isPeriodic requires a boolean array"},
    // 112
    {MOLE_ERR_INVALID_CURVILINEAR_GRID,
     "Curvilinear grids need user-provided nodal coordinates"},
    // 113
    {MOLE_ERR_INVALID_1D_CURVILINEAR,
     "Curvilinear grids fundamentally cannot be one dimensional"},
    // 114
    {MOLE_ERR_INVALID_NONUNIFORM_GRID,
     "Non-uniform grids need user-provided nodal coordinates"},
    // 115
    {MOLE_ERR_INVALID_ARRAY_INDEX,
     "One or more indices to the array are out of bound,"
     "check array dimensions"},
    // 116
    {MOLE_ERR_INVALID_NODAL_COORDINATES,
     "User-provided nodal coordinates do not agree with other "
     "uniform grid parameters passed"},
    // 117
    {MOLE_ERR_INVALID_CENTER_COORDINATES,
     "User-provided center coordinates do not agree with other "
     "uniform grid parameters passed"},
    // 118
    {MOLE_ERR_INVALID_NORMAL_FACE_COORDS,
     "User-provided normal face coordinates do not agree with "
     "other uniform grid parameters passed"},
    // 200
    {MOLE_ERR_INVALID_ARRAY_SIZE,
     "Array dimensions need to be natural numbers >= 1"},
    // 201
    {MOLE_ERR_ARRAY_SIZE_OVERFLOW,
     "Array dimensions too large to fit in memory"},
    // 202
    {MOLE_ERR_ARRAY_INDEX_OUTBOUNDS, "Array index is out of bounds."},
    // 203
    {MOLE_ERR_FAILED_ARRAY_ALLOC, "Array allocation failed."},
    // 204
    {MOLE_ERR_FAILED_ARRAY_RESIZE, "Array resize operation failed."},
    // 300
    {MOLE_ERR_DIVISION_BY_ZERO, "Division by zero."},
    // 301
    {MOLE_ERR_INF_VALUE, "Infinity value detected."},
    // 302
    {MOLE_ERR_NAN_VALUE, "NaN value detected."},
    // 303 - 310 (PROVISIONAL, pending sign-off)
    {MOLE_ERR_OP_INVALID_ORDER, "Operator order k must be 2, 4, 6 or 8."},
    {MOLE_ERR_OP_GRID_HAS_ERRORS,
     "Operator cannot be built because the input grid has errors."},
    {MOLE_ERR_OP_INSUFFICIENT_CELLS,
     "Number of cells along an axis must be at least 2k."},
    {MOLE_ERR_OP_UNSUPPORTED_TOPOLOGY, "Operator supports uniform grids only."},
    {MOLE_ERR_OP_INPUT_SIZE_MISMATCH,
     "Input array size does not match the operator."},
    {MOLE_ERR_OP_NOT_BUILT, "Operator was not built from a grid."},
    {MOLE_ERR_OP_DIV_INSUFFICIENT_CELLS,
     "Divergence needs at least 2k+1 cells along each axis."},
    {MOLE_ERR_OP_LAP_INSUFFICIENT_CELLS,
     "Laplacian needs at least 2k+1 cells along each axis."},
    // 500
    {MOLE_ERR_UTILS_INVALID_MESH_SIZE,
     "Meshgrid input vectors must have at least one element."},
    // 501
    {MOLE_ERR_UTILS_SIZE_MISMATCH,
     "Input vectors x and y must have the same number of elements."},
    // 502
    {MOLE_ERR_UTILS_ROW_MISMATCH,
     "Matrices A and B must have the same number of rows."},
    // 503
    {MOLE_ERR_UTILS_COL_MISMATCH,
     "Matrices A and B must have the same number of columns."},
    // 504
    {MOLE_ERR_UTILS_NOT_SQUARE, "Matrix A must be square."},
    // 505
    {MOLE_ERR_UTILS_RHS_ROW_MISMATCH,
     "The number of rows in A differs from the ones in rhs."},
    // 506
    {MOLE_ERR_UTILS_SINGULAR_MATRIX,
     "Factorization error: Matrix is singular."},
    // 507
    {MOLE_ERR_UTILS_TOO_FEW_POINTS,
     "Input vectors x and y must have at least two elements."},
    // 600
    {MOLE_ERR_BC_GRID_HAS_ERRORS,
     "The grid has not been validated or has errors; boundary "
     "conditions cannot be built on it. The grid's errors are listed "
     "below."},
    // 601
    {MOLE_ERR_BC_UNSUPPORTED_TOPOLOGY,
     "The function addScalarBC works only with uniform grids."},
    // 602
    {MOLE_ERR_BC_WRONG_SIDE_COUNT,
     "Wrong number of sides: alpha, beta and v need one entry per "
     "side (2 in 1D, 4 in 2D, 6 in 3D)."},
    // 603
    {MOLE_ERR_BC_INCOMPLETE_SIDE,
     "Incomplete boundary condition on a non-periodic side: alpha and "
     "beta must be finite and not both zero."},
    // 604
    {MOLE_ERR_BC_NOT_APPLIED,
     "addScalarBC: the boundary condition objects have errors; A and b "
     "were not modified."},
};

// MOLE_Error basic structure a stack of this structure is used to
// keep track of errors that occur within the MOLE framework.
struct MOLE_Errors {
  // Logged error codes
  int errCode;
  // Report location where the error occurred
  string errLocation;
  // Holds additional information on the error
  string paramError;
};

// MOLE_Error General Stack Operations
// 1. Initializes the error stack
// NOLINTNEXTLINE(runtime/references)
void MOLEerr_init(stack<MOLE_Errors> &errorStack);

// 2. Pushes an error onto the error stack
// NOLINTNEXTLINE(runtime/references)
void MOLEerr_log(stack<MOLE_Errors> &errorStack, int errCode,
                 const string &location, const string &inputParam = "");

// 3. Checks whether the error stack contains a specific error code
bool MOLEerr_contains(const stack<MOLE_Errors> &errorStack, int targetCode);

// 4. Checks whether there are any errors in the stack.
bool MOLEerr_haserrors(const stack<MOLE_Errors> &errorStack);

// 5. Removes a specific error from the stack
// NOLINTNEXTLINE(runtime/references)
void MOLEerr_remove(stack<MOLE_Errors> &errorStack, int targetCode);

// 6. These functions are used for printing the error stack to
// standard output
void MOLEerr_print(const stack<MOLE_Errors> &errorStack);

// 7. Writes error output to a log file (not implemented yet)
// NOLINTNEXTLINE(runtime/references)
void MOLEerr_dumpErrLog(stack<MOLE_Errors> &errorStack, string logType);

// 8. Applies a MOLE debug mode to an error stack
void MOLEerr_applyDebugMode(const stack<MOLE_Errors> &errorStack,
                            size_t debug_mode);

// ParamsNull is a struct used for reporting errors with any
// MOLE Grid Objects whenever the grid dimensionality has not been
// determined, and errors are occurring.
struct paramsNull {
  // Number of errors
  size_t num_errs = 0;
  // Types of MOLE errors
  stack<string> type_errs;
};

// NOLINTNEXTLINE(whitespace/comments)
#endif // CPP_SRC_INCLUDE_MOLE_ERRORS_H_
