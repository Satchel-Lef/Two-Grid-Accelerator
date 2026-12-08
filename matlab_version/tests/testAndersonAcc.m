function tests = testAndersonAcc
tests = functiontests(localfunctions);
end

function testStandardDefaultAndHistories(testCase)
A = diag([1, 2, 3, 4]);
b = ones(4, 1);
q = @(x) x + 0.15 * (b - A*x);
[x, X, r_norm, norms, residuals] = AndersonAcc(zeros(4, 1), A, b, q, 1, 1e-12, 2);
[explicit, explicitX] = AndersonAcc(zeros(4, 1), A, b, q, 1, 1e-12, 2, 'standard');

verifyEqual(testCase, x, [0.4333333333333333; 0.3833333333333334; ...
    0.3333333333333333; 0.2833333333333333], 'AbsTol', 1e-12);
verifyEqual(testCase, explicit, x, 'AbsTol', 1e-12);
verifyEqual(testCase, explicitX, X, 'AbsTol', 1e-12);
verifyEqual(testCase, residuals, A*X - b, 'AbsTol', 1e-12);
verifyEqual(testCase, norms, vecnorm(residuals, 2, 1), 'AbsTol', 1e-12);
verifyEqual(testCase, r_norm, norms(end), 'AbsTol', 1e-12);
end

function testResidualModes(testCase)
A = diag([1, 2, 3, 4]);
b = ones(4, 1);
q = @(x) x + diag([0.1, 0.12, 0.14, 0.16]) * (b - A*x);

xr = AndersonAcc(zeros(4, 1), A, b, q, 1, 1e-12, 2, 'r');
xf = AndersonAcc(zeros(4, 1), A, b, q, 1, 1e-12, 2, 'f');

verifyEqual(testCase, xr, [0.3597423269227168; 0.3832055579483530; ...
    0.3743452994013845; 0.3262350892305388], 'AbsTol', 1e-12);
verifyEqual(testCase, xf, [0.3248099667607690; 0.3478074329842459; ...
    0.3428285477886049; 0.3038783787268922], 'AbsTol', 1e-12);
end

function testInvalidMode(testCase)
A = eye(2);
b = ones(2, 1);
q = @(x) x + 0.5 * (b - A*x);

verifyError(testCase, @() AndersonAcc(zeros(2, 1), A, b, q, ...
    1, 1e-8, 20, 'invalid'), 'AndersonAcc:InvalidMode');
end
