function [x, x_his, r_norm, r_norm_his, r_his] = AndersonAcc(x_0, A, b, FP_meth, mMax, tol, max_its, mode)
%ANDERSONACC Anderson acceleration with standard, AAr, or AAf residuals.
%   MODE is 'standard' (default), 'r' (AAr), or 'f' (AAf).
%   R_HIS stores A*x-b; R_NORM_HIS stores its norms.

if nargin < 8 || isempty(mode)
    mode = 'standard';
end
if ~ischar(mode) && ~(isstring(mode) && isscalar(mode))
    error('AndersonAcc:InvalidMode', 'Mode must be standard, r, or f.');
end
mode = char(mode);
if ~ismember(mode, {'standard', 'r', 'f'})
    error('AndersonAcc:InvalidMode', 'Mode must be standard, r, or f.');
end

if strcmp(mode, 'r')
    res_func = @(s) b - A*s;
else
    res_func = @(s) s - FP_meth(s);
end

x = x_0;
x_his = [x_0, FP_meth(x_0)];
r_his = [];
r_norm_his = [];
for j = 1:2
    r_his(:, j) = residuals.comp_res_Ax_b(x_his(:, j), b, A);
    r_norm_his(j) = norm(r_his(:, j));
end
index = 2;
r_norm = r_norm_his(index);
r_0 = r_norm_his(1);

while (r_norm / r_0) > tol && index - 1 < max_its
    m_k = min(index - 1, mMax);
    for j = 1:m_k
        current = x_his(:, index-j+1);
        previous = x_his(:, index-j);
        if ~strcmp(mode, 'standard')
            current = FP_meth(current);
            previous = FP_meth(previous);
        end
        R(:, j) = res_func(current) - res_func(previous);
    end
    current = x_his(:, index);
    if ~strcmp(mode, 'standard')
        current = FP_meth(current);
    end
    target = res_func(current);
    alpha = (R' * R) \ (R' * target);
    correction = 0;
    for j = 1:m_k
        correction = correction + alpha(j) * ...
            (FP_meth(x_his(:, index-j+1)) - FP_meth(x_his(:, index-j)));
    end
    x = FP_meth(x_his(:, index)) - correction;
    index = index + 1;
    x_his(:, index) = x;
    r_his(:, index) = residuals.comp_res_Ax_b(x, b, A);
    r_norm = norm(r_his(:, index));
    r_norm_his(index) = r_norm;
end
end
