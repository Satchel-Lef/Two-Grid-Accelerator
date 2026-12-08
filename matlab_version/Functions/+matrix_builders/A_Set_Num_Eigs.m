% Construct a diagonal matrix with groups of repeated eigenvalues.

function A = A_Set_Num_Eigs(n,Num_Eigs)
A = n*ones(n,1);

dist_eigs = floor(n/Num_Eigs);

    if Num_Eigs >1

        for j= 1:Num_Eigs
            if j ==Num_Eigs
               A(n)=n;
            elseif j ==1
                for k = (j-1)*dist_eigs+1:(j)*dist_eigs
                    A(k)=1; %if its the first slot all the values are 1's
                end
            else
                for k = (j-1)*dist_eigs+1:(j)*dist_eigs
                    A(k)=j*dist_eigs;
                end
            end

        end

    end
 A =diag(A);
%Turn A into a sparse matrix
A= sparse(A);
end
