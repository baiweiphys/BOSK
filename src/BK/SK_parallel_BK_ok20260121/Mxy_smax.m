function M = Mxy_smax(S_sm,J,csnj,bxy1snj,bxy2snj,MatrixNo)
% @Description: Calculate matrix Mxy_smax for a SM plasmas.
% @Filename: Mxy_smax.m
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
ExNo = 5;
EyNo = 4;


idx_Mxy_sm = @(s,idx_n,j) SNJ2oneDim_sm(J,s,idx_n,j);

% Step 1
len_Mxy_sm = 2*S_sm*J + 1;
len_Mz_sm = S_sm*J + 1;


% Step 2: get the length of the maxwellian matrix
idx_BlkMatrix = getIndexOfBlkMatrix_sm(S_sm,J,MatrixNo);
firstIdx = idx_BlkMatrix(1)-1;


% Step 3: Create Matrix
len_row = len_Mxy_sm;
len_col = 2*len_Mxy_sm + len_Mz_sm + 8;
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
