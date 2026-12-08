function tests = testPaperExperiments
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.TestData.originalPath = path;
addpath(fullfile(root, 'Experiments', 'Paper_Results'));
end

function teardownOnce(testCase)
path(testCase.TestData.originalPath);
end

function testTableUsesRelativeToleranceAndUpdateCounts(testCase)
results = paper_results.run_table('convection', 1e-3, 4, 1, 500);

verifySize(testCase, results.iterations, [6, 1]);
verifyTrue(testCase, all(results.converged.n_16));
verifyLessThanOrEqual(testCase, results.relativeResidual.n_16, 1e-10 * ones(6, 1));

A = matrix_builders.Convection_Diffusion_2D(4, 1e-3);
b = ones(16, 1);
B = spdiags(1 ./ diag(A), 0, 16, 16);
q = @(x) x + B * (b - A*x);
rng(215);
x0 = rand(16, 1);
[~, ~, rNorm, its] = TGA(x0, A, B, b, 1, q, 1e-10, 501, 'TGA', 1, 0, 0);
verifyEqual(testCase, results.iterations{'TGA(1)', 'n_16'}, its - 1);
verifyEqual(testCase, results.relativeResidual{'TGA(1)', 'n_16'}, rNorm(end) / rNorm(1));
end

function testTableFlagsNonconvergence(testCase)
lastwarn('');
results = paper_results.run_table('poisson', [], 4, 1, 0);
[~, warningId] = lastwarn;
verifyEqual(testCase, warningId, 'paper_results:NotConverged');
verifyFalse(testCase, any(results.converged.n_16));
verifyTrue(testCase, all(isnan(results.iterations.n_16)));
verifyEqual(testCase, results.relativeResidual.n_16, ones(6, 1));
end
