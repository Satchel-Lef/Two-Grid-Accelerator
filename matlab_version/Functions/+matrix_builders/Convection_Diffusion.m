%---- Code for convection-diffusion equation
% discretized by finite-difference method
% Lu := -eta*u"(x) + u'(x)

function [M,h] = Convection_Diffusion(N, epsilon)
h = 1 / (N-1);
M = zeros(N, N);
    for j = 1:N
        % lower diagonal
        if j > 1
            M(j, j-1) = -epsilon / h^2 - 1 / h;
        end
        % diagonal
        M(j, j) = 1 / h + 2 * epsilon / h^2;
        % upper diagonal
        if j < N
            M(j, j+1) = -epsilon / h^2;
        end
    end
    M =sparse(M);
end

