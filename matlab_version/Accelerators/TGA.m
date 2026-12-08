function [X,r_his, r_norm, its, run_time, Method_name] =  TGA(x_0, A, B,b, m, q, tol,max_its,method,pre_smooth,post_smooth,FullPrint)
    %TGA Apply two-grid acceleration to the linear system A*x = b.
    %   [X, R_HIS, R_NORM, ITS, RUN_TIME, METHOD_NAME] = TGA(
    %       X_0, A, B, B_RHS, M, Q, TOL, MAX_ITS, METHOD, PRE_SMOOTH,
    %       POST_SMOOTH, FULLPRINT) returns iterate and residual
    %   histories and their norms. B is a scalar or matrix used in the
    %   acceleration; B_RHS is the right-hand side. Q is a smoothing
    %   function handle and M is the maximum history window.
    %
    %   TOL is relative to the initial residual norm. MAX_ITS limits the
    %   number of history columns, including the initial guess (default 1e5).
    %   METHOD selects 'AA' (default), 'AAr', 'AAf', 'NGMRES', 'NGMRESf',
    %   or 'TGA'. M=0 skips coarse correction. PRE_SMOOTH and POST_SMOOTH are the number of
    %   smoothing steps (both default to 0). Both smoothing counts may be
    %   zero. FULLPRINT controls the final summary (default 1).
    %
    %   ITS is the index of the final column in X and R_HIS and of the
    %   final entry in R_NORM. RUN_TIME is measured in seconds.
    %   TGA reports divergence if a residual norm is non-finite or exceeds
    %   ten times its initial value. A non-finite initial norm is an error.
    %   Version 4.3 uses QR factorization.
    
    
    validateattributes(m, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'nonnegative'});
    if nargin < 8 || isempty(max_its)
        max_its =10^5;
    end
    if nargin < 9 || isempty(method)
        method = 'AA';
    end
    if nargin < 10 || isempty(pre_smooth)
        pre_smooth =0;
    end
    if nargin < 11 || isempty(post_smooth)
        post_smooth =0;
    end
    if nargin < 12 || isempty(FullPrint)
        FullPrint = 1;
    end
    
    
    t0=tic;
    comp_res = @(d) b - A*d;
    X= x_0;
    
    r_his = [ comp_res(X(:,1)) ];
    r_norm = [norm(r_his(:,1))];
    if ~isfinite(r_norm(1))
        error('TGA:NonFiniteInitialResidual', 'The initial residual norm must be finite.');
    end
    
    its = 1;
    
    [S_R,S_x] = tga_helpers.makeS(A,B,method);
    %S_x = S_R*A^{-1} it just is missing the last A on the RHS. S_R is used to
    %update R, whereas S_x is used to update x in the coarse grid
    
    
    while (r_norm(its)/r_norm(1))> tol && its < max_its
        lastwarn('');
    
        x = X(:,its);
        %PRE-Smoothing
        if pre_smooth >=1
            x = smoothers.smoothing(x,q,pre_smooth);
        end
        res_temp = comp_res(x);
        if m > 0
            m_k = min(its-1, m);
            [P,R]= tga_helpers.make_P_and_R(X, r_his(:,end), S_R, its, ...
                m_k, method, B, res_temp, pre_smooth);
            A_C = R*R';
            w = R*S_x*res_temp;
            y = A_C\w;
            x = x + P*y;
        end
    
        %Post-Smoothing
        if post_smooth>=1
            x = smoothers.smoothing(x,q,post_smooth);
        end
        X(:,its+1)=x;
    
        r_his(:,its+1) = comp_res(x);
        r_norm(its+1)= norm (r_his(:,its+1));
    
        if ~isfinite(r_norm(its+1)) || r_norm(its+1)> 10*r_norm(1)
            its = its+1;
            fprintf('----   Method Diverged   ----\n Terminated at %d iterations \n', its)
            run_time=toc(t0);
            [Method_name,Method_name2] = tga_helpers.Make_name(method,m,pre_smooth,post_smooth);
            break
        end
    
        its =its+1;
    end
    run_time=toc(t0);
    
    
    [Method_name,Method_name2] = tga_helpers.Make_name(method,m,pre_smooth,post_smooth);
    
    if FullPrint==1
        fprintf('-----------------------------\n')
        fprintf(Method_name2)
        fprintf('\n terminated with residual norm = %e \n\n', r_norm(its));
        fprintf('and iteration count at %d \n', its);
        fprintf('Algorithm completed in %f seconds.\n', run_time);
        fprintf('-----------------------------\n')
    end

end

