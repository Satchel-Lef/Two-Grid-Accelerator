function [S_R,S_x] = makeS(A,B,method)
    n = size(A,1);
    I = speye(n);
    BA = B*A;
    %Make S, the substitute for A
    if strcmp(method, 'AA') || strcmp(method, 'NGMRESf')
        S_R = BA;
        S_x=B;
    elseif strcmp(method, 'NGMRES') || strcmp(method, 'TGA')
        S_R = A;
        S_x =I;
    elseif strcmp(method, 'AAr')
        S_R= A - A*BA;
        S_x = I-A*B;
    elseif strcmp(method, 'AAf')
        S_R = I -BA;
        S_x =S_R*B;
        S_R = S_R*BA;
    else
        error('TGA:InvalidMethod', 'Method must be TGA, AA, AAr, AAf, NGMRES, or NGMRESf.');
    end

end