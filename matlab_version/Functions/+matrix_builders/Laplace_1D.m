% Build the unscaled one-dimensional discrete Laplacian.
function A = Laplace_1D(n)
    A =2*diag(ones(n,1)) - diag( ones(n-1,1), -1) - diag(ones(n-1,1),1);
    A = sparse(A);
end