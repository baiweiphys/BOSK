function [ws,eigVec] = selected_solver_sk(kx,kz,plasmaParams,selected_ws)
% @Description: Given already-selected eigenvalues, 
% compute the corresponding eigenvectors.
% @Filename: selected_solver_pbk.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-9-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-07-26

params_with_unit;

% Input parameters
S = plasmaParams.S;
% J_opt = plasmaParams.J_opt;
% index_sk = plasmaParams.index_sk;
% index_sm = plasmaParams.index_sm;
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

%
csn = @(s,n) sk_csn(s,n,kz,kappas,vtsz,wcs,us0);
bsl = @(s,l) sk_bsl(s,l,kz,kappas,vtsz);
bsn = @(s,n) sk_bsn(s,n,kz,kappas,vtsz,As,wcs);

% for x-component
bx10_sk = sk_bx10(As,wps);
bx11sl = @(s,l) sk_bx11sl(s,l,bsl,As,wps);
bx12snl = @(s,n,l) sk_bx12snl(s,n,l,bsn,bsl,wps);
bx21snl = @(s,n,l) sk_bx21snl(s,n,l,bsl,As,wps);
bx22snl = @(s,n,l) sk_bx22snl(s,n,l,bsn,bsl,wps);

% for y-component
by11snl = @(s,n,l) -1.0*bx21snl(s,n,l);
by12snl = @(s,n,l) -1.0*bx22snl(s,n,l);
by20_sk = bx10_sk;
by21sl = @(s,l) bx11sl(s,l);
by22snl = @(s,n,l) bx12snl(s,n,l);

% for z-component
bzsl = @(s,l) sk_bzsl(s,l,bsl,wps);
% bzsl1 = @(s,l) 2.0*csn(s,0)*bzsl(s,l);
% bzsl2 = @(s,l) csn(s,0).^2*bzsl(s,l);


% Assemble matrix
%%%%%%%%%%%%%%%%%%%
% ExNo = 5 for Ex
% EyNo = 4 for Ey
% EzNo = 3 for Ez
% BxNo = 2 for Bx
% ByNo = 1 for By
% BzNo = 0 for Bz
%%%%%%%%%%%%%%%%%%%


% Step 1
% for x-component
Mx = Mx_sk(S,kappas,csn,bx10_sk,bx11sl,bx21snl,bx12snl,bx22snl); % for Jx

% for y-component
My = My_sk(S,kappas,csn,by20_sk,by11snl,by21sl,by12snl,by22snl); % for Jy

% for z-component
Mz = Mz_sk(S,kappas,csn,bzsl);

% Step 2
MatrixColLen = size(Mz,2);
O = zeros(6,MatrixColLen);

M = [Mx; My; Mz; O];

%% Step 3: Maxwell's equations for Ex
% kx = 0;

idx_Jx_sk = getIndexOfBlkMatrix_sk(kappas,1);
M(end-5,end-1) = M(end-5,end-1) + c2*kz; % for the first item of Ex
M(end-5,idx_Jx_sk(end)) = M(end-5,idx_Jx_sk(end)) - 1i/epsilon0; % for dJx of the second item of Ex

% Maxwell's equations for Ey
idx_Jy_sk = getIndexOfBlkMatrix_sk(kappas,2);
M(end-4,end-2) = M(end-4,end-2) - c2*kz; % for the first item of Ey
M(end-4,end) = M(end-4,end) + c2*kx; % for the second item of Ey
M(end-4,idx_Jy_sk(end)) = M(end-4,idx_Jy_sk(end)) - 1i/epsilon0; % for dJy of the third item of Ey

% Maxwell's equations Ez
idx_Jz_sk = getIndexOfBlkMatrix_sk(kappas,3); % for index of dJz
M(end-3,end-1) = M(end-3,end-1) - c2*kx;  % for the first item of Ez
M(end-3,idx_Jz_sk(end)) = M(end-3,idx_Jz_sk(end)) - 1i/epsilon0; % for the second item of Ez

% Maxwell's equations for Bx, By and Bz
M(end-2,end-4) = M(end-2,end-4) - kz;  % for Bx
M(end-1,end-5) = M(end-1,end-5) + kz;  % for the first item of By
M(end-1,end-3) = M(end-1,end-3) - kx;  % for the second item of By
M(end,end-4) = M(end,end-4) + kx;      % for Bz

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