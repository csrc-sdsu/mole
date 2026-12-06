function [passed, total, testFunctions] = test_grad2D(runTests)
% PURPOSE
% Test two-dimensional gradient construction and axis ordering.
%
% SYNTAX
% test_grad2D()
% [passed, total] = test_grad2D()
% [~, total, testFunctions] = test_grad2D(false)
%
% DESCRIPTION
% Runs independent cases in GNU Octave using the shared test utilities.
% Checks that G is sparse, has the right size, and matches the 1D
% gradients applied along x and y, for every order and every combination
% of periodic and nonperiodic axes. Also checks the input errors grad2D
% reports.
% Passing false lists case handles without executing them.
% Without output arguments, raises MOLETests:Failed if any case fails.
% ----------------------------------------------------------------------------
% SPDX-License-Identifier: GPL-3.0-or-later
% © 2008-2024 San Diego State University Research Foundation (SDSURF).
% See LICENSE file or https://www.gnu.org/licenses/gpl-3.0.html for details.
% ----------------------------------------------------------------------------
    if nargin < 1
        runTests = true;
    elseif ~islogical(runTests) || ~isscalar(runTests)
        error('MOLETests:InvalidInput', 'runTests must be a logical scalar.');
    end
    % Register case handles for direct execution and CI discovery.
    testFunctions = {@testAxisAssembly, @testLoggerForms, ...
        @testInvalidGrid, @testAxisCellCounts, ...
        @testInvalidDimension, @testInvalidPeriodicCount};
    total = numel(testFunctions);
    % Discovery returns the case list without constructing operators.
    if ~runTests
        passed = 0;
        return;
    end
    % Configure source paths, then collect the per-case results.
    mole_test_setup();
    [passed, total] = run_test_cases(testFunctions, nargout == 0);
end

function testAxisAssembly()
    % Cover every supported order and all x/y periodicity combinations.
    for k = [2,4,6,8]
        for px = [false,true]
            for py = [false,true]
                % Unequal axis sizes and spacings expose swapped axis errors
                grid = grid_fixture(2*k,2*k+3,px,py);
                G = grad2D(k,grid);
                % Nonperiodic axes include two boundary values in the input
                cx = grid.m+2*(~px);
                cy = grid.n+2*(~py);
                % Rows: the (m+~px)*n x-faces, then the m*(n+~py) y-faces.
                % A periodic axis stores its end face once.
                rows = (grid.m + ~px) * grid.n+grid.m * (grid.n + ~py);
                assert(issparse(G));
                assert(isequal(size(G),[rows,cx*cy]));
                % Form the reference by applying the existing 1D operators.
                [x,y] = axis_fixtures(grid);
                Gx = grad(k,x); Gy = grad(k,y);
                % Use a deterministic field that varies along both axes.
                U = reshape(sin(1:size(G,2)),size(Gx,2),size(Gy,2));
                % Apply Gx down each column of U. If y is nonperiodic, the
                % first and last columns hold y boundary values and are skipped.
                if py
                    xValues = Gx*U;
                else
                    xValues = Gx*U(:,2:end-1);
                end
                % Apply Gy along each row of U. If x is nonperiodic, the
                % first and last rows hold x boundary values and are skipped.
                if px
                    yValues = U*Gy.';
                else
                    yValues = U(2:end-1,:)*Gy.';
                end
                % G returns all x-derivatives, then all y-derivatives.
                expected = [xValues(:);yValues(:)];
                % Allow roundoff scaled by the operator and field magnitudes.
                tolerance = 128 * eps * max(1,norm(G,inf)*norm(U(:),inf));
                assert(norm(G*U(:)-expected,inf) <= tolerance);
            end
        end
    end
end

function testLoggerForms()
    % With or without an error object, grad2D returns the same G, prints
    % nothing, and records no errors.
    grid = grid_fixture(9,11,false,true);
    errors = MOLE_errors();
    defaultOutput = evalc('G = grad2D(4,grid);');
    explicitOutput = evalc('reference = grad2D(4,grid,errors);');
    assert(isequal(G,reference));
    assert(isempty(defaultOutput) && isempty(explicitOutput));
    assert(errors.getNumErrors() == 0);
end

function testInvalidGrid()
    % Reject a grid whose validation flag is false.
    grid = grid_fixture(9,11,false,false);
    grid.valid = false;
    errors = MOLE_errors();
    expect_mole_error(@() grad2D(4,grid,errors),'MOLE_ERR_OP_GRID_HAS_ERRORS',errors);
end

function testAxisCellCounts()
    % For k = 4, each axis needs 8 cells; fail each axis in turn.
    counts = [7,11;11,7];
    for index = 1:size(counts,1)
        grid = grid_fixture(counts(index,1),counts(index,2),false,false);
        errors = MOLE_errors();
        expect_mole_error(@() grad2D(4,grid,errors), ...
                          'MOLE_ERR_OP_INSUFFICIENT_CELLS',errors);
    end
end

function testInvalidDimension()
    % Reject a grid whose dim is not 2.
    grid = grid_fixture(9,11,false,false);
    grid.dim = 1;
    errors = MOLE_errors();
    expect_mole_error(@() grad2D(4,grid,errors),'MOLE_ERR_INVALID_GRID_DIM',errors);
end


function testInvalidPeriodicCount()
    % Two axes require two flags; test both one flag and three flags.
    for flags = {false, false(3,1)}
        grid = grid_fixture(9,11,false,false);
        grid.bc.isPeriodic = flags{1};
        errors = MOLE_errors();
        expect_mole_error(@() grad2D(4,grid,errors),'MOLE_ERR_INVALID_ISPERIODIC_DIM',errors);
    end
end

function grid = grid_fixture(m,n,px,py)
    % Set only the grid fields grad2D reads; no coordinate arrays are built.
    grid = struct('dim',2,'topology','uniform','valid',true, ...
                  'm',m,'n',n,'dx',.125,'dy',.23, ...
                  'bc',struct('isPeriodic',[px;py]));
end

function [x,y] = axis_fixtures(grid)
    % Build each axis's 1D grid the same way grad2D does.
    x = struct('dim',1,'topology',grid.topology,'valid',grid.valid, ...
               'm',grid.m,'dx',grid.dx,'bc',struct('isPeriodic',grid.bc.isPeriodic(1)));
    y = x;
    y.m = grid.n; y.dx = grid.dy;
    y.bc.isPeriodic = grid.bc.isPeriodic(2);
end
