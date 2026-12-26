function M = Mz_sk_mixed(S_sk,S_sm,kappas_sk,J,csn_sk,bzsl_sk)
% @Description: To obtain the Mz_sk_mixed matrix for the mixed distributions 
% of SK and SM plasmas in z-direction.
% @Filename: Mz_sk_mixed.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-10-16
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
EzNo = 3;

% Step 0
idz_slj = @(s,l,j) SLJ2oneDim_sk(kappas_sk,s,l,j);


% Step 1.1: Obtain the dimensions of submatrix M_sm.
len_Mxy_sm = 2*S_sm*J + 1;
len_Mz_sm = S_sm*J + 1;

% Step 1.2: Obtain the dimensions of submatrix M_sk.
len_SNLJ = sum(kappas_sk .* (kappas_sk+1));
len_SLJ = sum(kappas_sk .* (kappas_sk+3)/2);
len_Mxy_sk = len_SNLJ + 1;
len_Mz_sk = len_SLJ + 1;


% Step 2: get the first index of Mz_sk
MatrixNo = 3; % for Mz_sk (matrxi of dJz)
idx_BlkMatrix = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,MatrixNo);
firstIdx = idx_BlkMatrix(1)-1;


% Step 3: Create Matrix
% for SK matrix 
len_sk = 2*len_Mxy_sk + len_Mz_sk;

% for SM matrix 
len_sm = 2*len_Mxy_sm + len_Mz_sm;
%
len_row = len_Mz_sk;
len_col = len_sk + len_sm + 8;
M = zeros(len_row,len_col);


% Step 4: Assemble Matrix
for s=1:S_sk
    kappa_sk = kappas_sk(s);
    for l = 1:kappa_sk
        for jj = 1:l+1
            slj = idz_slj(s,l,jj);
            M(slj,firstIdx+slj) = M(slj,firstIdx+slj) + csn_sk(s,0);
            if (jj<=l)
                slj_next = idz_slj(s,l,jj+1); 
                M(slj,firstIdx+slj_next) = M(slj,firstIdx+slj_next)+1.0;
            end
            if(l>1 && jj==l-1)
                M(slj,end-EzNo) =  M(slj,end-EzNo) + bzsl_sk(s,l);
            end
            if(jj==l) 
                M(slj,end-EzNo) = M(slj,end-EzNo) + 2.0*csn_sk(s,0)*bzsl_sk(s,l);
            elseif(jj==l+1)
                M(slj,end-EzNo) = M(slj,end-EzNo) + csn_sk(s,0)^2*bzsl_sk(s,l); 
            end
        end
    end
end
    

% step 5: jz
for s=1:S_sk
    M(len_Mz_sk, end-EzNo) = M(len_Mz_sk, end-EzNo) + bzsl_sk(s,1);
    for l = 1:kappas_sk(s)
        col_sl1 = firstIdx + idz_slj(s,l,1);
        M(len_Mz_sk, col_sl1) = M(len_Mz_sk, col_sl1) + 1.0;
    end
end

end