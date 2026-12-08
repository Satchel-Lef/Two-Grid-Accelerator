function tests = testGMRES
tests = functiontests(localfunctions);
end

function testDiagonalAndResidualHistories(testCase)
A = diag([1, 2, 3, 4]);
b = ones(4, 1);
[X, r_his, r_norm] = GMRES(zeros(4, 1), A, b, 1e-12, 4);

verifyEqual(testCase, size(X, 2), 5);
verifyLessThanOrEqual(testCase, r_norm(end) / r_norm(1), 1e-12);
verifyEqual(testCase, r_his, b - A*X, 'AbsTol', 1e-12);
verifyEqual(testCase, r_norm, vecnorm(r_his, 2, 1), 'AbsTol', 1e-12);
end

function testRestartAndIterationLimit(testCase)
A = diag([1, 2, 3, 4]);
b = ones(4, 1);
[X, ~, r_norm] = GMRES(zeros(4, 1), A, b, 1e-12, 3, 2);

verifyEqual(testCase, size(X, 2), 4);
verifyGreaterThan(testCase, r_norm(end) / r_norm(1), 1e-12);
verifyLessThan(testCase, r_norm(end), r_norm(1));
end

function testRelativeStopping(testCase)
A = diag([1, 2, 3, 4]);
b = 0.01 * ones(4, 1);
[~, ~, r_norm] = GMRES(zeros(4, 1), A, b, 0.2, 10);

verifyGreaterThan(testCase, r_norm(end-1) / r_norm(1), 0.2);
verifyLessThanOrEqual(testCase, r_norm(end) / r_norm(1), 0.2);
end

function testExactInitialGuess(testCase)
A = diag([1, 2, 3, 4]);
x0 = ones(4, 1);
[X, r_his, r_norm] = GMRES(x0, A, A*x0, 1e-8, 10);

verifyEqual(testCase, X, x0);
verifyEqual(testCase, r_his, zeros(4, 1));
verifyEqual(testCase, r_norm, 0);
end

function testBreakdownIsReported(testCase)
lastwarn('');
[X, r_his, r_norm] = GMRES(zeros(2, 1), zeros(2), ones(2, 1), 1e-8, 2);
[~, id] = lastwarn;
verifyEqual(testCase, id, 'GMRES:Breakdown');
verifyEqual(testCase, X, zeros(2, 1));
verifyEqual(testCase, r_his, ones(2, 1));
verifyEqual(testCase, r_norm, sqrt(2), 'AbsTol', 1e-12);
end
