<!--
====================================================================
=                       MOLE 2.0 - C++                         =
====================================================================
 SPDX-License-Identifier: GPL-3.0-or-later
 Copyright (c) 2008-2024 San Diego State University Research 
 Foundation (SDSURF).
 See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for 
 details.
--------------------------------------------------------------------
File created: 12-11-2026
====================================================================
-->

# Subdirectory for MOLE 2.0 C++ boundary condition classes

Subdirectory and Pathname: **mole/cpp/src/boundaries/**

## Purpose

Subdirectory containing source implementations of the MOLE boundary
condition classes and their member functions. A boundary condition
is described on each side of a grid as alpha*u + beta*du/dn = v, with
n the outward normal. The coefficients (alpha, beta) and the values
(v) are held in separate objects, as in the legacy addScalarBC, and
both are built from an existing MOLE grid.

## List of Files in This Subdirectory (in alphabetical order)

+ **addscalarbc.cpp**: C++ implementation of addScalarBC, which applies
a BC and its BCValues to a linear system A*u = b built on a uniform
MOLE grid. Declarations are in mole/cpp/src/include/addscalarbc.h.
+ **MOLE_bcs.cpp**: C++ implementation of the MOLE boundary condition
classes BC (coefficients alpha and beta, one per side) and BCValues
(boundary values v, one array per side), with their construction
checks and custom wrappers to the MOLE error handling mechanisms.
Declarations are in mole/cpp/src/include/MOLE_bcs.h.
+ **README.md**: (this file)
