function [P,R] = TGA_Stab_mod(P,S_R,spd)

            [Q,R_temp] = qr(P);
            P = Q(:,1:size(R_temp,2));
        if spd==0
                R = P'*S_R';
        end
end