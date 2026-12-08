function [A, h] = Convection_Diffusion_2D(N, eta)
%CONVECTION_DIFFUSION_2D Scaled 2D diffusion and upwind convection operator.
%   N is the number of interior points in each direction. The convection
%   velocity is (0, 1); A is scaled by h^2, where h = 1/(N+1).
validateattributes(N, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'});
validateattributes(eta, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'});

[oneDimensional, h] = matrix_builders.Convection_Diffusion(N + 2, eta);
oneDimensional = oneDimensional(2:end-1, 2:end-1);
I = speye(N);
A = kron(h^2 * oneDimensional, I) + ...
    eta * kron(I, matrix_builders.Laplace_1D(N));
end
