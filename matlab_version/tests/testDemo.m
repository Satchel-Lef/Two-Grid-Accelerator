function tests = testDemo
tests = functiontests(localfunctions);
end

function testDemoConverges(testCase)
oldVisibility = get(groot, 'defaultFigureVisible');
restoreVisibility = onCleanup(@() set(groot, 'defaultFigureVisible', oldVisibility));
set(groot, 'defaultFigureVisible', 'off');
demoPath = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'TGA_demo.m');
run(demoPath);
closeFigure = onCleanup(@() close(fig));

verifyLessThanOrEqual(testCase, norm(b - A*x) / norm(b - A*x0), tol);
verifyEqual(testCase, its, size(X, 2));
verifyEqual(testCase, r_norm, vecnorm(r_his, 2, 1), 'AbsTol', 1e-12);
end
