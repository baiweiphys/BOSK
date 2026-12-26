function M = Mz_smax_mixed(S_sm,kappas_sk,J,csnj,bzsj,wps)
% @Description: Calculate matrix Mz_sm_mixed for the oblique 
% plasma wave model with a SM plasmas.
% @Filename: Mz_sm_mixed.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-21

% Assemble matrix
%%%%%%%%%%%%%%%%%%%
% ExNo = 7 for Jx1_sm
% EyNo = 6 for Jy1_sm
% ExNo = 5 for Ex
% EyNo = 4 for Ey
% EzNo = 3 for Ez
% BxNo = 2 for Bx
% ByNo = 1 for By
% BzNo = 0 for Bz
%%%%%%%%%%%%%%%%%%%
EzNo = 3;

params_with_unit;

idx_Mz_sm = @(s,jj) SJ2oneDim_sm(J,s,jj);

% Step 1.1: Obtain the dimensions of submatrix M_sm.
len_Mxy_sm = 2*S_sm*J + 1;
len_Mz_sm = S_sm*J + 1;

% Step 1.2: Obtain the dimensions of submatrix M_sk.
len_SNLJ = sum(kappas_sk .* (kappas_sk+1));
len_SLJ = sum(kappas_sk .* (kappas_sk+3)/2);
len_Mxy_sk = len_SNLJ + 1;
len_Mz_sk = len_SLJ + 1;


% Step 2: get the first index of Mx_sm
MatrixNo = 6; % for Mz_sm_mixed
idx_BlkMatrix = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,MatrixNo);
firstIdx = idx_BlkMatrix(1)-1;


% Step 3: Create Matrix
% for SK matrix 
len_sk = 2*len_Mxy_sk + len_Mz_sk;

% for SM matrix 
len_sm = 2*len_Mxy_sm + len_Mz_sm;
%
len_row = len_Mz_sm;
len_col = len_sk + len_sm + 8;
M = zeros(len_row,len_col);


% Step 4: Assemble Matrix
for s=1:S_sm
    M(len_Mz_sm,end-EzNo) = M(len_Mz_sm,end-EzNo) + 0.5i*epsilon0*wps(s)^2;
    for jj=1:J
        sj = idx_Mz_sm(s,jj);
        % for z_{sj}
        M(sj,firstIdx+sj) = M(sj,firstIdx+sj) + csnj(s,0,jj);
        M(sj,end-EzNo) = M(sj,end-EzNo) + bzsj(s,jj);
        % for Jz
        M(len_Mz_sm,firstIdx+sj) = M(len_Mz_sm,firstIdx+sj) + csnj(s,0,jj);
    end
end