function  [ws,eigVec] = selected_solver_sm(kx,kz,plasmaParams,selected_ws,options)
% @Description: Given already-selected eigenvalues, 
% compute the corresponding eigenvectors.
% @Filename: selected_solver_sm.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-9-03
% @LastEditors: Bai Wei
% @LastEditTime: 2026-06-25

arguments
    kx                  % Wavenumber in x-direction
    kz                  % Wavenumber in z-direction
    plasmaParams        % Structure containing plasma parameters
    selected_ws          % selected original eigenvalues (selected_w = wws(ik)*norm_factor)
    options.is_em = 1;  % Flag for electromagnetic solver (default: 1 = enabled)
end


params_with_unit;

% Input parameters
S = plasmaParams.S;
J_opt = plasmaParams.J_opt;
% index_sk = plasmaParams.index_sk;
% index_sm = plasmaParams.index_sm;
% kappas = plasmaParams.kappas;
vtsz = plasmaParams.vtsz;
% vtsx = plasmaParams.vtsx;
% Tsz = plasmaParams.Tsz;
% Tsx = plasmaParams.Tsx;
wps = plasmaParams.wps;
wcs = plasmaParams.wcs;
us0 = plasmaParams.us0;
% rhocs = plasmaParams.rhocs;
% lambdaDs = plasmaParams.lambdaDs;
As = plasmaParams.As;


J = floor(J_opt);  % Use the floor function to get the integer part

%
% lambdas = 0.5*kx.^2*rhocs.^2; % for argument of the modified bessel function

csnj = @(s,n,jj) sm_csnj(s,n,jj,J_opt,kz,vtsz,wcs,us0);
bsj = @(s,jj) sm_bsj(s,jj,J_opt,As);
bsnj = @(s,n,jj) sm_bsnj(s,n,jj,J_opt,kz,As,wcs,us0);

% for x-component (subtracted-Maxwellian) 
bx1_sm = sm_bx1(S,J,bsnj,csnj,wps,As);
bx1snj = @(s,n,jj) sm_bx1snj(s,n,jj,bsj,bsnj,csnj,wps);
bx2_sm = sm_bx2(S,J,bsnj,csnj,wps);
bx2snj = @(s,n,jj) sm_bx2snj(s,n,jj,bsj,bsnj,csnj,wps);

% for y-component (subtracted-Maxwellian) 
by1_sm = sm_by1(S,J,bsnj,csnj,wps);
by1snj = @(s,n,jj) sm_by1snj(s,n,jj,bsj,bsnj,csnj,wps);
by2_sm = sm_by2(S,J,bsnj,csnj,wps,As);
by2snj = @(s,n,jj) bx1snj(s,n,jj);


% for z-component (subtracted-Maxwellian) 
bzsj = @(s,jj) sm_bzsj(s,jj,kz,J_opt,csnj,wps,vtsz);


%% Assemble matrix
%%%%%%%%%%%%%%%%%%%
% ExyzNo = 7 for Jx1_sm
% ExyzNo = 6 for Jy1_sm
% ExyzNo = 5 for Ex
% ExyzNo = 4 for Ey
% ExyzNo = 3 for Ez
% BxyzNo = 2 for Bx
% BxyzNo = 1 for By
% BxyzNo = 0 for Bz
%%%%%%%%%%%%%%%%%%%

% Step 1
% for x-component
% by20 = 1i*epsilon0*sum(wps.^2);
Mx_sm = Mxy_smax(S,J,csnj,bx1snj,bx2snj,1); % Matrix No.1

% for y-component
My_sm = Mxy_smax(S,J,csnj,by1snj,by2snj,2); % Matrix No.2

% for z-component
Mz_sm = Mz_smax(S,J,csnj,bzsj,wps); % Matrix No.3

% Step 2
MatrixColLen = size(Mx_sm,2);
O = zeros(8, MatrixColLen);

M = [Mx_sm; My_sm; Mz_sm; O];

%% Step 3: The perturbed currents of first term of SM
% Incorporation the first-term of SM (Jx1_sm, Jy1_sm).

% for subtracted-Maxwellian Jx1
M(end-7,end-5) = M(end-7,end-5) + bx1_sm; % the first term of dEx
M(end-7,end-4) = M(end-7,end-4) + bx2_sm; % the second term of dEy

% for subtracted-Maxwellian Jy1
M(end-6,end-5) = M(end-6,end-5) + by1_sm; % the first term of dEx
M(end-6,end-4) = M(end-6,end-4) + by2_sm; % the second term of dEy

%% Step 4: Maxwell's equation
if options.is_em==1
    % Electromagnetic case (is_em=1, i.e., EM)
    % kx = 0;
    % Maxwell's equations for Ex
    idx_Jx_sm = getIndexOfBlkMatrix_sm(S,J,1);
    M(end-5,end-1) = M(end-5,end-1) + c2*kz; % for the first item of Ex
    M(end-5,end-7) = M(end-5,end-7) - 1i/epsilon0; % for dJx1
    M(end-5,idx_Jx_sm(1:end-1)) = M(end-5,idx_Jx_sm(1:end-1)) - 1i/epsilon0; % for dJx2

    % Maxwell's equations for Ey
    idx_Jy_sm = getIndexOfBlkMatrix_sm(S,J,2);
    M(end-4,end-2) = M(end-4,end-2) - c2*kz; % for the first item of Ey
    M(end-4,end) = M(end-4,end) + c2*kx; % for the second item of Ey
    M(end-4,end-6) = M(end-4,end-6) - 1i/epsilon0; % for dJy1
    M(end-4,idx_Jy_sm(1:end-1)) = M(end-4,idx_Jy_sm(1:end-1)) - 1i/epsilon0; % for dJy2

    % Maxwell's equations Ez
    idx_Jz_sm = getIndexOfBlkMatrix_sm(S,J,3);
    M(end-3,end-1) = M(end-3,end-1) - c2*kx;  % for the first item of Ez
    M(end-3,idx_Jz_sm(1:end-1)) = M(end-3,idx_Jz_sm(1:end-1)) - 1i/epsilon0; % for dJz

    % Maxwell's equations for Bx, By and Bz
    M(end-2,end-4) = M(end-2,end-4) - kz; % for Bx
    M(end-1,end-5) = M(end-1,end-5) + kz; % for the first item of By
    M(end-1,end-3) = M(end-1,end-3) - kx; % for the second item of By
    M(end,end-4) = M(end,end-4) + kx;     % for Bz
elseif options.is_em==0
    % Electrostatic case (is_em=0, i.e., ES)
    % kx = 0;
    % Maxwell's equations for Ex
    idx_Jx_sm = getIndexOfBlkMatrix_sm(S,J,1);
    M(end-5,end-7) = M(end-5,end-7) - 1i/epsilon0; % for dJx1
    M(end-5,idx_Jx_sm(1:end-1)) = M(end-5,idx_Jx_sm(1:end-1)) - 1i/epsilon0; % for dJx2

    % Maxwell's equations for Ey
    idx_Jy_sm = getIndexOfBlkMatrix_sm(S,J,2);
    M(end-4,end-6) = M(end-4,end-6) - 1i/epsilon0; % for dJy1
    M(end-4,idx_Jy_sm(1:end-1)) = M(end-4,idx_Jy_sm(1:end-1)) - 1i/epsilon0; % for dJy2

    % Maxwell's equations Ez
    idx_Jz_sm = getIndexOfBlkMatrix_sm(S,J,3);
    M(end-3,idx_Jz_sm(1:end-1)) = M(end-3,idx_Jz_sm(1:end-1)) - 1i/epsilon0; % for dJz

    % Maxwell's equations for Bx, By and Bz
    M(end-2,:) = 0; % for Bx
    M(end-1,:) = 0; % for By
    M(end,:) = 0;   % for Bz
end

%% %%%%%%%% Solver
npl = size(selected_ws,1);
nw = size(M,1);
for i = 1:npl
    sigma = selected_ws(i);
    % [V,D]=eigs(double(M), 1, sigma);
    % eigVec(:,i) = V;
    % ws(:,i) = D;
    
    % or
    [V,D]=eigs(double(M), nw, sigma);
    w = diag(D);
    [~,idx] = min(abs(w-sigma));
    eigVec(:,i) = V(:,idx);
    ws(i) = w(idx);
end


% for i = 1:npl
%     A = double(M) - selected_ws(i) * eye(size(M));
%     v = null(A);
%     v = v(:,1);                  % in case of degeneracy
%     v = v / norm(v);             % normalize
%     % optional: fix global phase
%     [~, idx] = max(abs(v));
%     v = v * exp(-1i * angle(v(idx)));
% 
%     eigVec(:,i) = v;
%     ws(:,i)     = selected_ws(i);   % keep the original eigenvalue
% end

end