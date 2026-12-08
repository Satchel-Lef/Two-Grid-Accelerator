function tests = testMatrixBuilders
tests = functiontests(localfunctions);
end

function testImportedOneDimensionalLaplacian(testCase)
import matrix_builders.*

expected = sparse([2 -1 0; -1 2 -1; 0 -1 2]);
verifyEqual(testCase, Laplace_1D(3), expected);
end

function testTwoDimensionalLaplacian(testCase)
oneDimensional = sparse([2 -1; -1 2]);
expected = kron(oneDimensional, speye(2)) + kron(speye(2), oneDimensional);

verifyEqual(testCase, matrix_builders.Laplace_2D(2), expected);
end

function testConvectionDiffusionOutputs(testCase)
[A, h] = matrix_builders.Convection_Diffusion(3, 0.25);

verifyEqual(testCase, h, 0.5);
verifyEqual(testCase, A, sparse([4 -1 0; -3 4 -1; 0 -3 4]));
end

function testTwoDimensionalConvectionDiffusion(testCase)
[A, h] = matrix_builders.Convection_Diffusion_2D(2, 0.25);
L = sparse([2 -1; -1 2]);
upwind = sparse([1 0; -1 1]);
expected = 0.25 * (kron(L, speye(2)) + kron(speye(2), L)) + ...
    (1/3) * kron(upwind, speye(2));

verifyEqual(testCase, h, 1/3);
verifyEqual(testCase, A, expected, 'AbsTol', 1e-14);
end
