function [P, R, P_raw] = make_P_and_R(X, res_current, S, its, m_k, method, B, res_presmoothed, pre_smooth)

    if strcmp(method, 'TGA')
        num_differences = max(m_k - (pre_smooth > 0), 0);
    else
        num_differences = m_k;
    end
    P = X(:, its-(1:num_differences)) - X(:, its-(0:num_differences-1));

    if strcmp(method, 'TGA')
        P(:, end+1) = -B * res_current;
        if pre_smooth > 0
            P(:, end+1) = -B * res_presmoothed;
        end
    elseif strcmp(method, 'NGMRES') || strcmp(method, 'NGMRESf')
        P(:, end+1) = -res_current;
    end

    P_raw = P;
    [Q,R_temp] = qr(P);
    P = Q(:,1:size(R_temp,2));

    R = P'*S';
           
end
