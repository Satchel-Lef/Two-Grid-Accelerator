function u_out = richardson_it(u_in, A,b,w)
u_out = u_in + w*(b -A*u_in);
end
