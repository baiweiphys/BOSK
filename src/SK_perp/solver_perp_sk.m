function [w,eigVec] = solver_perp_sk(kx,kz,plasmaParams,sp,EPS0)
% @Description: To calculate the roots for the perpendicular propagation
% plasma wave model with a SK distribution.
% @Filename: solver_perp_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-07-24


params_with_unit;

% Input parameters
S = plasmaParams.S;
% J_opt = plasmaParams.J_opt;
% index_sk = plasmaParams.index_sk;
% index_sm = plasmaParams.index_sm;
kappas = plasmaParams.kappas;
vtsz = plasmaParams.vtsz;
vtsx = plasmaParams.vtsx;
% Tsz = plasmaParams.Tsz;
% Tsx = plasmaParams.Tsx;
wps = plasmaParams.wps;
wcs = plasmaParams.wcs;
us0 = plasmaParams.us0;
rhocs = plasmaParams.rhocs;
% As = plasmaParams.As;
Ns = plasmaParams.Ns;
betas = plasmaParams.betas;
deltas = plasmaParams.Deltas;
% lambdaDs = plasmaParams.lambdaDs;
lambdas = 0.5*kx^2*rhocs.^2; % for argument of the modified bessel function


% for x-component
bx1sn = @(s,n) sk_bx1sn(s,n,kappas,betas,deltas,wps,lambdas,EPS0);
bx2sn = @(s,n) sk_bx2sn(s,n,kappas,betas,deltas,wps,lambdas,EPS0);

% for y-component
by1sn = @(s,n) sk_by1sn(s,n,kappas,betas,deltas,wps,lambdas,EPS0);
by2sn = @(s,n) sk_by2sn(s,n,kappas,betas,deltas,wps,lambdas,EPS0);

% for z-component
bz3_sk = sk_bz3(S,Ns,kappas,deltas,vtsz,vtsx,wps,us0);
bz3sn = @(s,n) sk_bz3sn(s,n,kappas,betas,deltas,vtsz,vtsx,wps,lambdas,us0,EPS0);


%% Assemble matrix
%%%%%%%%%%%%%%%%%%%
% ExNo = 5 for Ex
% EyNo = 4 for Ey
% EzNo = 3 for Ez
% BxNo = 2 for Bx
% ByNo = 1 for By
% BzNo = 0 for Bz
%%%%%%%%%%%%%%%%%%%
% ExNo = 5;
% EyNo = 4;
% EzNo = 3;

%% Step 1
% for x-component
Mx = Mxy_sk(S,Ns,wcs,bx1sn,bx2sn,1); % No.1

% for y-component
My = Mxy_sk(S,Ns,wcs,by1sn,by2sn,2); % No.2

% for z-component
Mz = Mz_sk(S,Ns,wcs,bz3_sk,bz3sn); % No.3


% Step 2
MatrixColLen = size(Mx,2);
O = zeros(6,MatrixColLen);

M = [Mx; My; Mz; O];

%% Step 3: Maxwell's equations
% kz = 0;
% for Ex
idx_jx = getIndexOfBlkMatrix_sk(S,Ns,1);
M(end-5,end-1) = M(end-5,end-1) + c2*kz; % for the first item of Ex
M(end-5,idx_jx(1:end-1)) = M(end-5,idx_jx(1:end-1)) - 1i/epsilon0; % for the second item of Ex

% for Ey
idx_jy = getIndexOfBlkMatrix_sk(S,Ns,2);
M(end-4,end-2) = M(end-4,end-2) - c2*kz; % for the first item of Ey
M(end-4,end) = M(end-4,end) + c2*kx; % for the second item of Ey
M(end-4,idx_jy(1:end-1)) = M(end-4,idx_jy(1:end-1)) - 1i/epsilon0; % for the third item of Ey

% for Ez
idx_jz = getIndexOfBlkMatrix_sk(S,Ns,3);
M(end-3,end-1) = M(end-3,end-1) - c2*kx;  % for the first item of Ez
M(end-3,idx_jz(1:end-1)) = M(end-3,idx_jz(1:end-1)) - 1i/epsilon0; % for the second item of Ez

% for Bx, By and Bz
M(end-2,end-4) = M(end-2,end-4) - kz; % for Bx
M(end-1,end-5) = M(end-1,end-5) + kz; % for the first item of By
M(end-1,end-3) = M(end-1,end-3) - kx; % for the second item of By
M(end,end-4) = M(end,end-4) + kx;     % for Bz

%% %%%%%%%% Solver
if(sp==0) 
    % for eig()
    % [V,D] = eig(M);
    [V,D] = eig(double(M));
elseif(sp==1) 
    % for sparse eigs();
    [V,D] = eigs(sparse(double(M)),size(M,1)); 
    % [V,D] = eigs(sparse(double(M)),100,'largestimag'); 
else 
    % Convert M to a gpuArray
    M_gpu = gpuArray(double(M));
    [V,D] = eig(M_gpu);
    V = gather(V);
    D = gather(D);
end

omega = diag(D);
[~,idx]=sort(imag(omega),'descend');
% [wr,ind]=sort(real(omega),'descend');
w = omega(idx);
w(abs(w)==min(abs(w))) = NaN+1i*NaN; % remove zero solution

eigVec = V(:,idx);
