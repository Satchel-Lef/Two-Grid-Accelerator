function x_out= coarse_grid_update(x_in,P,A_C,R_res_temp)
y =P*(A_C\R_res_temp);

x_out = x_in + y;%Coarse grid correct

end