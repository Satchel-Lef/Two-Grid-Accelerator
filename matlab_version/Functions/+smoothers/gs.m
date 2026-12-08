%% Gauss-Seidel 
% function does not need to have DL passed through
% but it will be faster is DL is not changing

function [x] = gs(x, A, b, DL)
if nargin <4|| isempty(DL)
    DL = tril(A);
end

% Forward Gauss-Seidel smoother 
    % GS iteration
    x = x + DL\(b - A*x);   
  
end