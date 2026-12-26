function M = Mz_sk(S_sk,kappas_sk,csn_sk,bzsl_sk)
% @Description: To obtain matrix Mz_sk for SK plasmas in z-direction.
% @Filename: Mz_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-08-12
% @LastEditors: Bai Wei
% @LastEditTime: 2026.01.13


% Assemble matrix
%%%%%%%%%%%%%%%%%%%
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


% Step 1: Obtain the dimensions of submatrix Msk.
len_SNLJ = sum(kappas_sk .* (kappas_sk+1));
len_SLJ = sum(kappas_sk .* (kappas_sk+3)/2);
len_Mxy_sk = len_SNLJ + 1;
len_Mz_sk = len_SLJ + 1;


% Step 2: get the first index of Mz_sk
MatrixNo = 3; % for Mz_sk (matrxi of dJz)
idx_BlkMatrix = getIndexOfBlkMatrix_sk(kappas_sk,MatrixNo);
firstIdx = idx_BlkMatrix(1)-1;

% Step 3: Create Matrix
len_row = len_Mz_sk;
len_col = 2*len_Mxy_sk + len_Mz_sk + 6;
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
