function results = run_table(problem, eta, gridSizes, windows, maxUpdates)
%RUN_TABLE Compare the six TGA formulations for the paper experiments.
if nargin < 3
    gridSizes = [16, 32];
end
if nargin < 4
    windows = [1, 2, 5, 10];
end
if nargin < 5
    maxUpdates = 5000;
end

tol = 1e-10;
methods = {'AA', 'AAr', 'AAf', 'NGMRES', 'NGMRESf', 'TGA'};
counts = nan(numel(windows) * numel(methods), numel(gridSizes));
relativeResidual = nan(size(counts));
converged = false(size(counts));
rowNames = cell(size(counts, 1), 1);
columnNames = cell(1, numel(gridSizes));
rng(215);

for gridIndex = 1:numel(gridSizes)
    N = gridSizes(gridIndex);
    if strcmp(problem, 'poisson')
        A = matrix_builders.Laplace_2D(N);
    elseif strcmp(problem, 'convection')
        A = matrix_builders.Convection_Diffusion_2D(N, eta);
    else
        error('paper_results:InvalidProblem', 'Problem must be poisson or convection.');
    end
    n = N^2;
    columnNames{gridIndex} = sprintf('n_%d', n);
    b = ones(n, 1);
    B = spdiags(1 ./ diag(A), 0, n, n);
    q = @(x) x + B * (b - A*x);
    x0 = rand(n, 1);

    for windowIndex = 1:numel(windows)
        m = windows(windowIndex);
        for methodIndex = 1:numel(methods)
            method = methods{methodIndex};
            row = (windowIndex - 1) * numel(methods) + methodIndex;
            rowNames{row} = sprintf('%s(%d)', method, m);
            if methodIndex <= 3
                pre = 0;
                post = 1;
            else
                pre = 1;
                post = 0;
            end
            [~, ~, rNorm, its] = TGA(x0, A, B, b, m, q, tol, ...
                maxUpdates + 1, method, pre, post, 0);
            relativeResidual(row, gridIndex) = rNorm(end) / rNorm(1);
            converged(row, gridIndex) = isfinite(relativeResidual(row, gridIndex)) ...
                && relativeResidual(row, gridIndex) <= tol;
            if converged(row, gridIndex)
                counts(row, gridIndex) = its - 1;
            else
                warning('paper_results:NotConverged', ...
                    '%s, n=%d did not converge after %d updates (relative residual %g).', ...
                    rowNames{row}, n, its - 1, relativeResidual(row, gridIndex));
            end
        end
    end
end

results.iterations = array2table(counts, 'VariableNames', columnNames, 'RowNames', rowNames);
results.relativeResidual = array2table(relativeResidual, 'VariableNames', columnNames, 'RowNames', rowNames);
results.converged = array2table(converged, 'VariableNames', columnNames, 'RowNames', rowNames);
disp(results.iterations)
end
