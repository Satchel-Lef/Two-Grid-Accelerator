function [X, r_his, r_norm] = GMRES(x0, A, b, tol, max_its, restart)
%GMRES Solve A*x=b using restarted GMRES.
%   X, R_HIS and R_NORM contain the iterate, b-A*x residual, and
%   residual-norm histories, including the initial guess. TOL is relative
%   to the initial residual norm; MAX_ITS is the maximum update count.
%   RESTART is the maximum Krylov dimension, defaulting to size(A,1).

validateattributes(A, {'double', 'single'}, {'2d', 'square', 'nonempty', 'finite'});
n = size(A, 1);
validateattributes(x0, {'double', 'single'}, {'column', 'numel', n, 'finite'});
validateattributes(b, {'double', 'single'}, {'column', 'numel', n, 'finite'});
validateattributes(tol, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'});
validateattributes(max_its, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'nonnegative'});
if nargin < 6 || isempty(restart)
    restart = n;
else
    validateattributes(restart, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'});
    restart = min(restart, n);
end

X = x0;
r_his = b - A*x0;
r_norm = norm(r_his);
initial_norm = r_norm(1);
if initial_norm == 0
    return
end

while r_norm(end) / initial_norm > tol && size(X, 2)-1 < max_its
    start = X(:, end);
    beta = r_norm(end);
    steps = min(restart, max_its - (size(X, 2)-1));
    V = zeros(n, steps+1, 'like', x0);
    H = zeros(steps+1, steps, 'like', x0);
    V(:, 1) = r_his(:, end) / beta;
    for j = 1:steps
        w = A*V(:, j);
        scale = norm(w);
        for i = 1:j
            H(i, j) = V(:, i)'*w;
            w = w - H(i, j)*V(:, i);
        end
        H(j+1, j) = norm(w);
        H_current = H(1:j+1, 1:j);
        if rank(H_current) < j
            warning('GMRES:Breakdown', 'The GMRES least-squares problem is rank deficient; returning the history so far.');
            return
        end
        rhs = zeros(j+1, 1, 'like', x0);
        rhs(1) = beta;
        candidate = start + V(:, 1:j)*(H_current \ rhs);
        residual = b - A*candidate;
        X(:, end+1) = candidate;
        r_his(:, end+1) = residual;
        r_norm(end+1) = norm(residual);
        if r_norm(end) / initial_norm <= tol
            break
        end
        if H(j+1, j) <= eps(scale)
            warning('GMRES:Breakdown', 'The Krylov basis broke down before convergence; returning the history so far.');
            return
        end
        V(:, j+1) = w / H(j+1, j);
    end
end
end
