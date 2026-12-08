% Compare the standalone methods with their two-grid formulations.
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
addpath(fullfile(root, 'Accelerators'), fullfile(root, 'Functions'));

N = 16;
n = N^2;
A = matrix_builders.Laplace_2D(N);
b = ones(n, 1);
B = 1/8;
rng(215);
x0 = rand(n, 1);
q = @(x) x + B * (b - A*x);
m = 1;
tol = 1e-10;
maxUpdates = 5000;

[~, ~, ~, rAA] = AndersonAcc(x0, A, b, q, m, tol, maxUpdates);
[~, ~, rTGAAA] = TGA(x0, A, B, b, m, q, tol, maxUpdates + 1, 'AA', 0, 1, 0);
[~, ~, rNG] = NGMRES(x0, A, b, m, q, tol, maxUpdates);
[~, ~, rTGANG] = TGA(x0, A, B, b, m, q, tol, maxUpdates + 1, 'NGMRES', 1, 0, 0);

histories = {rAA, rTGAAA, rNG, rTGANG};
labels = {'AA(1)', 'TGA(1;0,1)-AA', 'NGMRES(1)', 'TGA(1;1,0)-NG'};
for i = 1:numel(histories)
    if ~isfinite(histories{i}(end)) || histories{i}(end) > tol * histories{i}(1)
        warning('paper_results:NotConverged', '%s did not reach the requested tolerance.', labels{i});
    end
end
for pair = [1, 3]
    reference = histories{pair};
    reformulation = histories{pair + 1};
    if numel(reference) ~= numel(reformulation) || ...
            max(abs(reference - reformulation)) > 1e-8 * reference(1)
        warning('paper_results:EquivalenceMismatch', ...
            '%s and %s residual histories differ.', labels{pair}, labels{pair + 1});
    end
end

figure
semilogy(0:numel(rAA)-1, rAA, '-k', 'DisplayName', labels{1});
hold on
semilogy(0:numel(rTGAAA)-1, rTGAAA, '--dk', 'MarkerIndices', 1:15:numel(rTGAAA), 'DisplayName', labels{2});
semilogy(0:numel(rNG)-1, rNG, '-.k', 'DisplayName', labels{3});
semilogy(0:numel(rTGANG)-1, rTGANG, ':ok', 'MarkerIndices', 1:2:numel(rTGANG), 'DisplayName', labels{4});
hold off
legend('show');
xlabel('Iteration, k');
ylabel('||r^k||_2');
