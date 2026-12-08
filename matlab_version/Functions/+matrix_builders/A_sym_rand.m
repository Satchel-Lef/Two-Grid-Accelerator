%makes a random symetric matrix A of size n
function A = A_sym_rand(n)
A = rand(n,n);
A= triu(A,1) + diag(diag(A)) + triu(A,1)';
end