function tests = testSmoothers
tests = functiontests(localfunctions);
end

function testIndividualSmoothers(testCase)
A = [4 -1 0; -1 4 -1; 0 -1 4];
b = ones(3, 1);
x = zeros(3, 1);
D = diag(diag(A));
L = -tril(A, -1);
U = -triu(A, 1);

verifyEqual(testCase, smoothers.richardson_it(x, A, b, 1 / norm(A, 1)), ...
    ones(3, 1) / 6, 'AbsTol', 1e-12);
verifyEqual(testCase, smoothers.Weight_Jacobi(x, b, 0.8, L, U, diag(1 ./ diag(A))), ...
    0.2 * ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(testCase, smoothers.gs(x, A, b), ...
    [0.25; 0.3125; 0.328125], 'AbsTol', 1e-12);

w = 2 / (1 + sqrt(7 / 8));
first = w / 4;
second = w * (1 + first) / 4;
third = w * (1 + second) / 4;
verifyEqual(testCase, smoothers.SOR(x, b, smoothers.w_opt(D, L, U), D, L, U), ...
    [first; second; third], 'AbsTol', 1e-12);
end

function testImportedTridiagonalJacobi(testCase)
import smoothers.*

A = [4 -1 0; -1 4 -1; 0 -1 4];
b = ones(3, 1);
[x, residual] = Tri_d_W_Jacobi(zeros(3, 1), A, b, 0.8);

verifyEqual(testCase, x, 0.2 * ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(testCase, residual, norm(b - A * x), 'AbsTol', 1e-12);
end
