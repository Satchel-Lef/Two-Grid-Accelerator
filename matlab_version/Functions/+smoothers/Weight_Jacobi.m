%%Weighted Jacobi Iteration
function u_out = Weight_Jacobi(u_in,b,w,L,U,D_inv)

    u_out = (1-w)*u_in + w*D_inv*(b+(L+U)*u_in);
end