%Based on Yunhui's Alt NGMRES paper 2026
function [A, b] = off_diag_blk_A(l,k)

   for j=1:k
      I = ones(j*l-1,1);
      B = diag(I,-1);
      B(1,j*l) =1;
      M(j).mat =  sparse(B);
   end
   
   A = blkdiag(M.mat);
   b = zeros(size(A,1),1);
   q=1;

   for i =1:k-1
      q = q + i*l;
      b(q)=1;
   end
end