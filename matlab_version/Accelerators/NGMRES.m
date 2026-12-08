function [x, r, r_norm, f_norm] = NGMRES(x, A, b, m, q, tol, max_its, print_bool, mode)
%NGMRES Nonlinear GMRES with linear or fixed-point residuals.
%   MODE is 'r' (default) or 'f'. TOL is relative to the initial
%   linear residual norm. X and R contain iterate and residual histories.
%   R_NORM and F_NORM contain norms of A*x-b and x-q(x), respectively.

if nargin < 8 || isempty(print_bool)
    print_bool = 0;
end
if nargin < 9 || isempty(mode)
    mode = 'r';
end
if ~ischar(mode) && ~(isstring(mode) && isscalar(mode))
    error('NGMRES:InvalidMode', 'Mode must be r or f.');
end
mode = char(mode);
if ~ismember(mode, {'r', 'f'})
    error('NGMRES:InvalidMode', 'Mode must be r or f.');
end

res = @(d) A*d-b;
f = @(d) d-q(d);
if strcmp(mode, 'r')
    selected_residual = res;
else
    selected_residual = f;
end

r = res(x);
r_norm = norm(r);
f_norm = norm(f(x));
selected_his = selected_residual(x);
qx = q(x);
selected_qx = selected_residual(qx);
W = selected_qx - selected_his;
alpha = (W'*W) \ (W'*selected_qx);
x(:, 2) = qx - alpha*(qx-x);
r(:, 2) = res(x(:, 2));
r_norm(2) = norm(r(:, 2));
f_norm(2) = norm(f(x(:, 2)));
selected_his(:, 2) = selected_residual(x(:, 2));

k = 2;
while r_norm(end)/r_norm(1) > tol && k <= max_its
    m_k = min(m, k-1);
    qx = q(x(:, end));
    selected_qx = selected_residual(qx);
    W = [];
    for j = 1:(m_k+1)
        W(:, j) = selected_qx - selected_his(:, k-j+1);
    end
    alpha = (W'*W) \ (W'*selected_qx);
    x_temp = qx;
    for j = 1:(m_k+1)
        x_temp = x_temp - alpha(j)*(qx-x(:, k-j+1));
    end
    x(:, k+1) = x_temp;
    r(:, k+1) = res(x_temp);
    r_norm(k+1) = norm(r(:, k+1));
    f_norm(k+1) = norm(f(x_temp));
    selected_his(:, k+1) = selected_residual(x_temp);
    k = k+1;
end

if print_bool == 1
    fprintf('-----------------------------\n')
    fprintf('NGMRES terminated with residual norm = %e \n\n', r_norm(k));
    fprintf('NGMRES terminated at iteration count at %d \n', k-1);
    fprintf('-----------------------------\n')
end
end
