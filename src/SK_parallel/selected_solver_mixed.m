function [ws,eigVec] = selected_solver_mixed(kx,kz,plasmaParams,selected_ws)
% @Description: Given already-selected eigenvalues, 
% compute the corresponding eigenvectors.
% @Filename: selected_solver_mixed.m
% @Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
% @Date: 2026-01-14
% @LastEditors: Bai Wei
% @LastEditTime: 2026-07-26

params_with_unit;

% Input parameters
% S = plasmaParams.S;
J_opt = plasmaParams.J_opt;
index_sk = plasmaParams.index_sk;
index_sm = plasmaParams.index_sm;
kappas = plasmaParams.kappas;
vtsz = plasmaParams.vtsz;
% vtsx = plasmaParams.vtsx;
% Tsz = plasmaParams.Tsz;
% Tsx = plasmaParams.Tsx;
wps = plasmaParams.wps;
wcs = plasmaParams.wcs;
us0 = plasmaParams.us0;
% rhocs = plasmaParams.rhocs;
As = plasmaParams.As;
% lambdaDs = plasmaParams.lambdaDs;

J = floor(J_opt);  % Use the floor function to get the integer part


% for SK distribution 
S_sk = sum(index_sk);
kappas_sk = kappas(index_sk);
vtsz_sk = vtsz(index_sk);
% vtsx_sk = vtsx(index_sk);
% Tsz_sk = Tsz(index_sk);
% Tsx_sk = Tsx(index_sk);
wps_sk = wps(index_sk);
wcs_sk = wcs(index_sk);
us0_sk = us0(index_sk);
As_sk = As(index_sk);
% rhocs_sk = rhocs(index_sk);
% lambdaDs_sk = lambdaDs(index_sk);
% lambdas_sk = lambdas(index_sk);


% for SM plasma
S_sm = sum(index_sm);
% kappas_sm = kappas(index_sm);
vtsz_sm = vtsz(index_sm);
% vtsx_sm = vtsx(index_sm);
% Tsz_sm = Tsz(index_sm);
% Tsx_sm = Tsx(index_sm);
wps_sm = wps(index_sm);
wcs_sm = wcs(index_sm);
us0_sm = us0(index_sm);
As_sm = As(index_sm);
% rhocs_sm = rhocs(index_sm);
% lambdaDs_sm = lambdaDs(index_sm);
% lambdas_sm = lambdas(index_sm);


%% for SK distribution plasma
csn = @(s,n) sk_csn(s,n,kz,kappas_sk,vtsz_sk,wcs_sk,us0_sk);
bsl = @(s,l) sk_bsl(s,l,kz,kappas_sk,vtsz_sk);
bsn = @(s,n) sk_bsn(s,n,kz,kappas_sk,vtsz_sk,As_sk,wcs_sk);

% for x-component
bx10_sk = sk_bx10(As_sk,wps_sk);
bx11sl = @(s,l) sk_bx11sl(s,l,bsl,As_sk,wps_sk);
bx12snl = @(s,n,l) sk_bx12snl(s,n,l,bsn,bsl,wps_sk);
bx21snl = @(s,n,l) sk_bx21snl(s,n,l,bsl,As_sk,wps_sk);
bx22snl = @(s,n,l) sk_bx22snl(s,n,l,bsn,bsl,wps_sk);

% for y-component
by11snl = @(s,n,l) -1.0*bx21snl(s,n,l);
by12snl = @(s,n,l) -1.0*bx22snl(s,n,l);
by20_sk = bx10_sk;
by21sl = @(s,l) bx11sl(s,l);
by22snl = @(s,n,l) bx12snl(s,n,l);

% for z-component
bzsl = @(s,l) sk_bzsl(s,l,bsl,wps_sk);


%% for SM distribution plasma
csnj = @(s,n,jj) sm_csnj(s,n,jj,J_opt,kz,vtsz_sm,wcs_sm,us0_sm);
bsj = @(s,jj) sm_bsj(s,jj,J_opt,As_sm);
bsnj = @(s,n,jj) sm_bsnj(s,n,jj,J_opt,kz,As_sm,wcs_sm,us0_sm);

% for x-component (subtracted-Maxwellian) 
bx1_sm = sm_bx1(S_sm,J,bsnj,csnj,wps_sm,As_sm);
bx1snj = @(s,n,jj) sm_bx1snj(s,n,jj,bsj,bsnj,csnj,wps_sm);
bx2_sm = sm_bx2(S_sm,J,bsnj,csnj,wps_sm);
bx2snj = @(s,n,jj) sm_bx2snj(s,n,jj,bsj,bsnj,csnj,wps_sm);

% for y-component (subtracted-Maxwellian) 
by1_sm = sm_by1(S_sm,J,bsnj,csnj,wps_sm);
by1snj = @(s,n,jj) sm_by1snj(s,n,jj,bsj,bsnj,csnj,wps_sm);
by2_sm = sm_by2(S_sm,J,bsnj,csnj,wps_sm,As_sm);
by2snj = @(s,n,jj) bx1snj(s,n,jj);

% for z-component (subtracted-Maxwellian) 
bzsj = @(s,jj) sm_bzsj(s,jj,kz,J_opt,csnj,wps_sm,vtsz_sm);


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

%% Step 1: SK plasma matrix
% for x-component
Mx_sk = Mx_sk_mixed(S_sk,S_sm,kappas_sk,J,csn,bx10_sk,bx11sl,bx21snl,bx12snl,bx22snl);  % Matrix No.1


% for y-component
My_sk = My_sk_mixed(S_sk,S_sm,kappas_sk,J,csn,by20_sk,by11snl,by21sl,by12snl,by22snl);  % Matrix No.2


% for z-component
Mz_sk = Mz_sk_mixed(S_sk,S_sm,kappas_sk,J,csn,bzsl); % Matrix No.3


%% Step 2:  bi-Maxwellian plasma matrix
% for x-component
Mx_sm = Mxy_smax_mixed(S_sm,kappas_sk,J,csnj,bx1snj,bx2snj,4); % Matrix No.4

% for y-component
My_sm = Mxy_smax_mixed(S_sm,kappas_sk,J,csnj,by1snj,by2snj,5); % Matrix No.5

% for z-component
Mz_sm = Mz_smax_mixed(S_sm,kappas_sk,J,csnj,bzsj,wps_sm); % Matrix No.6


%% Step 3: Assemble matrix based on the maxied distribution of SK and SM plasmas.
M_sk = [Mx_sk; My_sk; Mz_sk];
M_sm = [Mx_sm; My_sm; Mz_sm];

MatrixColLen_mixed = size(M_sm,2);
O = zeros(8,MatrixColLen_mixed);

M = [M_sk; M_sm; O];

%% Step 5: The perturbed currents of first term of SM
% Incorporation the first-term of SM (Jx1_sm, Jy1_sm).

% for subtracted-Maxwellian Jx1
M(end-7,end-5) = M(end-7,end-5) + bx1_sm; % the first term of dEx
M(end-7,end-4) = M(end-7,end-4) + bx2_sm; % the second term of dEy

% for subtracted-Maxwellian Jy1
M(end-6,end-5) = M(end-6,end-5) + by1_sm; % the first term of dEx
M(end-6,end-4) = M(end-6,end-4) + by2_sm; % the second term of dEy

%% Step 5.1: The perturbed currents of Maxwell's equations for the SK plasmas
% Maxwell's equations for Ex                   
idx_Jx_sk = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,1);
M(end-5,idx_Jx_sk(end)) = M(end-5,idx_Jx_sk(end)) - 1i/epsilon0; % for the second item of Ex

% Maxwell's equations for Ey
idx_Jy_sk = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,2);
M(end-4,idx_Jy_sk(end)) = M(end-4,idx_Jy_sk(end)) - 1i/epsilon0; % for the third item of Ey

% Maxwell's equations Ez
idx_Jz_sk = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,3);
M(end-3,idx_Jz_sk(end)) = M(end-3,idx_Jz_sk(end)) - 1i/epsilon0; % for the second item of Ez

%% Step 5.2: The perturbed currents of Maxwell's equations for the subtracted-Maxwellian plasmas
% kx = 0;
% Maxwell's equations for Ex
idx_Jx_sm = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,4);
M(end-5,end-1) = M(end-5,end-1) + c2*kz; % for the first item of Ex
M(end-5,end-7) = M(end-5,end-7) - 1i/epsilon0; % for dJx1_sm
M(end-5,idx_Jx_sm(1:end-1)) = M(end-5,idx_Jx_sm(1:end-1)) - 1i/epsilon0; % for dJx2_sm

% Maxwell's equations for Ey
idx_Jy_sm = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,5);
M(end-4,end-2) = M(end-4,end-2) - c2*kz; % for the first item of Ey
M(end-4,end) = M(end-4,end) + c2*kx; % for the second item of Ey
M(end-4,end-6) = M(end-4,end-6) - 1i/epsilon0; % for dJy1_sm
M(end-4,idx_Jy_sm(1:end-1)) = M(end-4,idx_Jy_sm(1:end-1)) - 1i/epsilon0; % for dJy2_sm

% Maxwell's equations for Ez
idx_Jz_sm = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,6);
M(end-3,end-1) = M(end-3,end-1) - c2*kx;  % for the first item of Ez
M(end-3,idx_Jz_sm(1:end-1)) = M(end-3,idx_Jz_sm(1:end-1)) - 1i/epsilon0; % for dJz_sm

%% Step 6: Maxwell's equations for the perturbed quantities of Bx, By and Bz.
M(end-2,end-4) = M(end-2,end-4) - kz; % for Bx
M(end-1,end-5) = M(end-1,end-5) + kz; % for the first item of By
M(end-1,end-3) = M(end-1,end-3) - kx; % for the second item of By
M(end,end-4) = M(end,end-4) + kx;     % for Bz

%% Solver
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
