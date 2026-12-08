function A = A(n,modfact)

A=speye(n);
endblock = ((n-modfact+1):1:n);%make sure we have modfact # of n at the end
A(endblock,endblock) = n*A(endblock,endblock); %make the end values n

for j=3:(n-modfact)
    if mod(j,modfact) == 0 && modfact ~=2
        val = j+2;
        val = j+1;
    elseif mod(j,modfact) == 0 && modfact == 2
        val = j;
    elseif j ==3 && mod(j,modfact) ~= 0
        val =j;
    end
    A(j,j) = val;

end



