%% Set up the package paths
% This script can be run from any current folder.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'Accelerators'), fullfile(root, 'Functions'));

%% Define the linear system A*x = b
% The 2D Laplacian uses N interior points in each direction.
N = 8;
A = matrix_builders.Laplace_2D(N);
n = size(A, 1);
b = ones(n, 1);
x0 = zeros(n, 1);

%% Define the fixed-point smoother
% B is the inverse diagonal of A. The smoother q applies one Jacobi step.
B = spdiags(1 ./ diag(A), 0, n, n);
q = @(x) x + B * (b - A*x);

%% Choose TGA parameters and solve
% m is the history window; tol is relative to the initial residual.
% max_its counts history columns, including x0, not just updates.
m = 2;
tol = 1e-10;
max_its = 501;
method = 'TGA';
pre_smooth = 1;
post_smooth = 0;
full_print = 0;

% Other methods are 'AA', 'AAr', 'AAf', 'NGMRES', and 'NGMRESf'.
% For standard AA, use method = 'AA', pre_smooth = 0, post_smooth = 1.
% For NGMRES, use method = 'NGMRES', pre_smooth = 1, post_smooth = 0.
[X, r_his, r_norm, its, run_time, method_label] = TGA( ...
    x0, A, B, b, m, q, tol, max_its, method, pre_smooth, post_smooth, full_print);

%% Inspect the solution and convergence history
% X and r_his contain columns for each iterate and residual, including x0.
% its is the final column index, so the number of updates is its - 1.
x = X(:, end);
relative_residual = r_norm / r_norm(1);
fprintf('%s: %d updates, relative residual %.3e, %.3f seconds\n', ...
    method_label, its - 1, relative_residual(end), run_time);
if ~isfinite(relative_residual(end)) || relative_residual(end) > tol
    warning('TGA_demo:NotConverged', 'The requested tolerance was not reached.');
end

fig = figure;
semilogy(0:its-1, relative_residual);
xlabel('Updates');
ylabel('Relative residual norm');
title('Two-grid acceleration');
grid on
