function tests = testNGMRES
tests = functiontests(localfunctions);
end

function testDefaultModeAndRelativeStopping(testCase)
A = diag([1, 2, 3, 4]);
b = 0.01 * ones(4, 1);
q = @(x) x + diag([0.1, 0.12, 0.14, 0.16]) * (b - A*x);

[X, r, r_norm, f_norm] = NGMRES(zeros(4, 1), A, b, 1, q, 0.3, 3);
[explicit, ~, explicit_norm] = NGMRES(zeros(4, 1), A, b, 1, q, 0.3, 3, 0, 'r');
[Xf, ~, f_mode_norm] = NGMRES(zeros(4, 1), A, b, 1, q, 0.3, 3, 0, 'f');

verifyEqual(testCase, size(X, 2), 3);
verifyEqual(testCase, size(Xf, 2), 3);
verifyGreaterThan(testCase, r_norm(2) / r_norm(1), 0.3);
verifyLessThanOrEqual(testCase, r_norm(3) / r_norm(1), 0.3);
verifyGreaterThan(testCase, f_mode_norm(2) / f_mode_norm(1), 0.3);
verifyLessThanOrEqual(testCase, f_mode_norm(3) / f_mode_norm(1), 0.3);
verifyEqual(testCase, explicit, X, 'AbsTol', 1e-12);
verifyEqual(testCase, explicit_norm, r_norm, 'AbsTol', 1e-12);
verifyEqual(testCase, r, A*X - b, 'AbsTol', 1e-12);
verifyEqual(testCase, r_norm, vecnorm(r, 2, 1), 'AbsTol', 1e-12);
expected_f_norm = arrayfun(@(k) norm(X(:, k) - q(X(:, k))), 1:size(X, 2));
verifyEqual(testCase, f_norm, expected_f_norm, 'AbsTol', 1e-12);
end

function testFixedPointModeUsesFixedPointHistory(testCase)
A = diag([1, 2, 3, 4]);
b = ones(4, 1);
q = @(x) x + diag([0.1, 0.12, 0.14, 0.16]) * (b - A*x);
f = @(x) x - q(x);
x0 = zeros(4, 1);

[X, r, r_norm, f_norm] = NGMRES(x0, A, b, 1, q, 0, 2, 0, 'f');
qx = q(X(:, 2));
W = [f(qx) - f(X(:, 2)), f(qx) - f(x0)];
alpha = (W'*W) \ (W'*f(qx));
expected = qx - [qx-X(:, 2), qx-x0]*alpha;

verifyEqual(testCase, size(X, 2), 3);
verifyEqual(testCase, X(:, 3), expected, 'AbsTol', 1e-12);
verifyEqual(testCase, r, A*X - b, 'AbsTol', 1e-12);
verifyEqual(testCase, r_norm, vecnorm(r, 2, 1), 'AbsTol', 1e-12);
verifyEqual(testCase, f_norm, arrayfun(@(k) norm(f(X(:, k))), 1:3), 'AbsTol', 1e-12);
end

function testInvalidMode(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x + 0.5 * (b - A*x);

verifyError(testCase, @() NGMRES(zeros(2, 1), A, b, 1, q, ...
    1e-8, 20, 0, 'invalid'), 'NGMRES:InvalidMode');
end
