%2d Laplace equation generator
function A = Laplace_2D(n1)
A_1D = matrix_builders.Laplace_1D(n1);
I = speye(n1,n1);
A = kron(A_1D,I)+kron(I,A_1D);
end