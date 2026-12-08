function x = SOR(x,b,w,D,L,U)
% Perform one SOR iteration using the supplied matrix components D, L, and U.

x_temp = (w*U+ (1-w)*D)*x + w*b;
x = (D-w*L)\x_temp;

end