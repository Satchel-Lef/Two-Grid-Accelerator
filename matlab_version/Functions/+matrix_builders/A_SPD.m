% Generate a random symmetric positive semidefinite matrix using rand.
% The result is positive definite when the random matrix has full rank.
function A = A_SPD(n)
A =rand(n);
A =A'*A;
end
