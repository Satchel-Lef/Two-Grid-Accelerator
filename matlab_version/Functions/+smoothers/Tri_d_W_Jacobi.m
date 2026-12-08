%Jacobi iteration
%Coded by S. Lefebvre 2024
%Jacobi Iteration Function: solve Au =b using Jacobi iteration
%This takes a tridiagonal matrix and does 1 iteration of Jacobi method
function [u_out, res] = Tri_d_W_Jacobi(u_in, A, b,alpha)
    if nargin < 4
        alpha = 1; 
        %This is just normal Jacobi else it acts 
        % like weighted Jacobi
    end
    
    %find the size of A to use for jacobi
    n =size(A,1);
    %break if the dimensions of A and u_in don't match
    if size(u_in,1) ~= n
        error('A and x_in are of incompatible dimensions')
    end
   
    %preallocate memory for out
    u_out =zeros(n,1);
    u_out(1,1) = ( 1-alpha )*u_in(1) + ( alpha/A(1,1) )*(b(1,1) - A(1,2)*u_in(2,1) );
    u_out(n,1) = ( 1-alpha )*u_in(n) + ( alpha/A(n,n) )*( b(n,1) - A(n,n-1)*u_in(n-1,1) );
    
    for i = 2:n-1
        u_out(i,1) = ( 1-alpha )*u_in(i) + ( alpha/A(i,i) )*( b(i) - A(i, i-1)*u_in(i-1) - A(i, i+1)*u_in(i+1) );
    end
    
    %Find the residual
    res = norm (b-A*u_out);


 end

