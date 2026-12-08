function tests = testTGA
tests = functiontests(localfunctions);
end

function testDocumentedExampleConverges(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x + 0.5 * (b - A * x);

[X, r_his, r_norm, its] = TGA(zeros(2, 1), A, 1, b, 1, q, ...
    1e-8, 20, 'AA', 1, 0, 0);

verifyLessThanOrEqual(testCase, norm(b - A * X(:, end)), 1e-8 * norm(b));
verifyEqual(testCase, its, size(X, 2));
verifyEqual(testCase, size(r_his, 2), size(X, 2));
verifyEqual(testCase, r_norm, vecnorm(r_his, 2, 1), 'AbsTol', 1e-12);
end

function testExactInitialGuessRequiresNoUpdate(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x + 0.5 * (b - A * x);

[X, r_his, r_norm, its] = TGA(b, A, 1, b, 1, q, ...
    1e-8, 20, 'AA', 1, 0, 0);

verifyEqual(testCase, X, b);
verifyEqual(testCase, r_his, zeros(2, 1));
verifyEqual(testCase, r_norm, 0);
verifyEqual(testCase, its, 1);
end

function testZeroSmoothingDefaultMatchesExplicit(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x + 0.5 * (b - A * x);
[X1, ~, r1, it1] = TGA(zeros(2, 1), A, 1, b, 1, q, ...
    1e-8, 20, 'NGMRES', 0);
[X2, ~, r2, it2] = TGA(zeros(2, 1), A, 1, b, 1, q, ...
    1e-8, 20, 'NGMRES', 0, 0, 0);
verifyEqual(testCase, X1, X2, 'AbsTol', 1e-12);
verifyEqual(testCase, r1, r2, 'AbsTol', 1e-12);
verifyEqual(testCase, it1, it2);
verifyLessThanOrEqual(testCase, r1(end), 1e-8 * r1(1));
end

function testStagnationStopsAtHistoryLimit(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x;
[X, ~, r_norm, its] = TGA(zeros(2, 1), A, 1, b, 0, q, ...
    1e-8, 3, 'AA', 0, 0, 0);
verifyEqual(testCase, its, 3);
verifyEqual(testCase, size(X, 2), 3);
verifyEqual(testCase, r_norm, repmat(norm(b), 1, 3), 'AbsTol', 1e-12);
end

function testAAfDoesNotPrintIntermediateMatrix(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x + 0.5 * (b - A * x);

output = evalc('TGA(zeros(2, 1), A, 0.5, b, 1, q, 1e-8, 2, ''AAf'', 1, 0, 0);');

verifyEmpty(testCase, strtrim(output));
end

function testDivergenceReturnsFinalHistoryIndex(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x - 20 * (b - A * x);

[X, r_his, r_norm, its] = TGA(zeros(2, 1), A, 1, b, 0, q, ...
    1e-8, 20, 'AA', 1, 0, 0);

verifyGreaterThan(testCase, r_norm(end), 10 * r_norm(1));
verifyEqual(testCase, its, size(X, 2));
verifyEqual(testCase, its, size(r_his, 2));
verifyEqual(testCase, its, numel(r_norm));
verifyEqual(testCase, r_his(:, its), b - A * X(:, its), 'AbsTol', 1e-12);
verifyEqual(testCase, r_norm(its), norm(r_his(:, its)), 'AbsTol', 1e-12);
end

function testNonFiniteResidualReportsDivergence(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) nan(size(x));

output = evalc('[X, ~, r_norm, its] = TGA(zeros(2, 1), A, 1, b, 0, q, 1e-8, 20, ''AA'', 1, 0, 0);');

verifyTrue(testCase, contains(output, 'Method Diverged'));
verifyEqual(testCase, its, size(X, 2));
verifyFalse(testCase, isfinite(r_norm(its)));
end

function testNonFiniteInitialResidualIsRejected(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x;

verifyError(testCase, @() TGA([NaN; 0], A, 1, b, 0, q, ...
    1e-8, 20, 'AA', 1, 0, 0), 'TGA:NonFiniteInitialResidual');
end

function testTGABasisWithPresmoothing(testCase)
X = [1 2 4 7; 0 1 1 2; 2 0 3 1; 0 2 1 4];
A = diag([2, 3, 4, 5]);
B = diag([1, 2, 3, 4]);
r = [1; 0; 1; 0];
r_pre = [0; 1; 0; 1];

[P, R, raw] = tga_helpers.make_P_and_R(X, r, A, 4, 2, 'TGA', B, r_pre, 1);
verifyEqual(testCase, raw, [X(:, 3)-X(:, 4), -B*r, -B*r_pre]);
verifyEqual(testCase, R, P'*A', 'AbsTol', 1e-12);

[~, ~, raw_first] = tga_helpers.make_P_and_R(X(:, 1), r, A, 1, 0, 'TGA', B, r_pre, 1);
verifyEqual(testCase, raw_first, [-B*r, -B*r_pre]);

[~, ~, raw_m1] = tga_helpers.make_P_and_R(X, r, A, 4, 1, 'TGA', B, r_pre, 1);
verifyEqual(testCase, raw_m1, [-B*r, -B*r_pre]);
end

function testTGABasisWithoutPresmoothing(testCase)
X = [1 2 4 7; 0 1 1 2; 2 0 3 1; 0 2 1 4];
A = diag([2, 3, 4, 5]);
r = [1; 2; 3; 4];

[P, R, raw] = tga_helpers.make_P_and_R(X, r, A, 4, 2, 'TGA', 0.5, r, 0);
verifyEqual(testCase, raw, [X(:, 3)-X(:, 4), X(:, 2)-X(:, 3), -0.5*r]);
verifyEqual(testCase, R, P'*A', 'AbsTol', 1e-12);
end

function testTGACoarseCorrectionAfterPresmoothing(testCase)
A = diag([1, 2, 3, 4]);
B = diag([0.1, 0.12, 0.14, 0.16]);
b = ones(4, 1);
x0 = zeros(4, 1);
q = @(x) x + B*(b - A*x);
x_pre = q(x0);
r_pre = b - A*x_pre;
P = [-B*(b - A*x0), -B*r_pre];
expected = x_pre + P*((P'*A'*A*P) \ (P'*A'*r_pre));

[X, r_his] = TGA(x0, A, B, b, 1, q, 0, 2, 'TGA', 1, 0, 0);

verifyEqual(testCase, X(:, 2), expected, 'AbsTol', 1e-12);
verifyEqual(testCase, r_his(:, 2), b - A*expected, 'AbsTol', 1e-12);
end

function testTGACoarseCorrectionWithoutPresmoothing(testCase)
A = diag([1, 2, 3]);
B = 0.2;
b = ones(3, 1);
x0 = zeros(3, 1);
q = @(x) x + B*(b - A*x);
P = -B*(b - A*x0);
expected = x0 + P*((P'*A'*A*P) \ (P'*A'*(b - A*x0)));

X = TGA(x0, A, B, b, 1, q, 0, 2, 'TGA', 0, 0, 0);

verifyEqual(testCase, X(:, 2), expected, 'AbsTol', 1e-12);
end

function testZeroWindowUsesOnlySmoothing(testCase)
A = diag([1, 2]);
b = ones(2, 1);
q = @(x) x + 0.1*(b - A*x);
methods = {'TGA', 'AA', 'AAr', 'AAf', 'NGMRES', 'NGMRESf'};
expected = q(q(q(zeros(2, 1))));

for i = 1:numel(methods)
    [X, ~, ~, its] = TGA(zeros(2, 1), A, 0.1, b, 0, q, ...
        0, 2, methods{i}, 2, 1, 0);
    verifyEqual(testCase, X(:, end), expected, 'AbsTol', 1e-12);
    verifyEqual(testCase, its, 2);
end
end

function testInvalidMethod(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x;
verifyError(testCase, @() TGA(zeros(2, 1), A, 1, b, 1, q, ...
    1e-8, 2, 'invalid', 1, 0, 0), 'TGA:InvalidMethod');
end
