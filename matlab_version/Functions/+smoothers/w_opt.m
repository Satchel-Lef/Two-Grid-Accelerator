function w = w_opt(D,L,U)
B = inv(D)*(L+U);
w = max(abs(eigs(B)));
w = 2/(1+sqrt(1-w^2));
end