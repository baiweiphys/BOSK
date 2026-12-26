function M = Mxy_smax_mixed(S_sm,kappas_sk,J,csnj,bxy1snj,bxy2snj,MatrixNo)
% @Description: Calculate the Mxy_mixed_sm matrix for the oblique plasma 
% wave model incorporating a mixed distribution of SK and SM plasmas.
% @Filename: Mxy_mixed_sm.m
% @Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2026.01.21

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
ExNo = 5;
EyNo = 4;


idx_Mxy_sm = @(s,idx_n,j) SNJ2oneDim_sm(J,s,idx_n,j);

% Step 1.1: Obtain the dimensions of submatrix M_sm.
len_Mxy_sm = 2*S_sm*J + 1;
len_Mz_sm = S_sm*J + 1;

% Step 1.2: Obtain the dimensions of submatrix M_sk.
len_SNLJ = sum(kappas_sk .* (kappas_sk+1));
len_SLJ = sum(kappas_sk .* (kappas_sk+3)/2);
len_Mxy_sk = len_SNLJ + 1;
len_Mz_sk = len_SLJ + 1;


% Step 2: get the first index of Mxy_sm
% MatrixNo = 4; % for Mx_sm_mixed
% MatrixNo = 5; % for My_sm_mixed
idx_BlkMatrix = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,MatrixNo);
firstIdx = idx_BlkMatrix(1)-1;


% Step 3: Create Matrix
% for SK matrix 
len_sk = 2*len_Mxy_sk + len_Mz_sk;

% for SM matrix 
len_sm = 2*len_Mxy_sm + len_Mz_sm;
%
len_row = len_Mxy_sm;
len_col = len_sk + len_sm + 8;
M = zeros(len_row,len_col);


% Step 4: Assemble Matrix
Nvec = [-1,1];
for s=1:S_sm
    for idx_n=1:2
        n = Nvec(idx_n);
        for jj=1:J
            snj = idx_Mxy_sm(s,idx_n,jj);
            % for xy_{snj}
            M(snj,firstIdx+snj) = M(snj,firstIdx+snj) + csnj(s,n,jj);
            M(snj,end-ExNo) = M(snj,end-ExNo) + bxy1snj(s,n,jj);
            M(snj,end-EyNo) = M(snj,end-EyNo) + bxy2snj(s,n,jj);
            % for Jxy2
            M(len_Mxy_sm,firstIdx+snj) = M(len_Mxy_sm,firstIdx+snj) + csnj(s,n,jj);
            M(len_Mxy_sm,end-ExNo) = M(len_Mxy_sm,end-ExNo) + bxy1snj(s,n,jj);
            M(len_Mxy_sm,end-EyNo) = M(len_Mxy_sm,end-EyNo) + bxy2snj(s,n,jj);
        end
    end
end