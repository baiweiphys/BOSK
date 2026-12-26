function M = My_sk(S_sk,kappas_sk,csn_sk,by20_sk,by11snl,by21sl,by12snl,by22snl)
% @Description: To obtain matrix My_sk for SK plasmas in y-direction.
% @Filename: My_sk.m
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
ExNo = 5;
EyNo = 4;

% Step 0
idy_snlj = @(s,idx_n,l,j) SNLJ2oneDim_sk(kappas_sk,s,idx_n,l,j);


% Step 1: Obtain the dimensions of submatrix Msk.
len_SNLJ = sum(kappas_sk .* (kappas_sk+1));
len_SLJ = sum(kappas_sk .* (kappas_sk+3)/2);
len_Mxy_sk = len_SNLJ + 1;
len_Mz_sk = len_SLJ + 1;


% Step 2: get the first index of My_sk
MatrixNo = 2; % for My_sk
idx_BlkMatrix = getIndexOfBlkMatrix_sk(kappas_sk,MatrixNo);
firstIdx = idx_BlkMatrix(1)-1;

% Step 3: Create Matrix
len_row = len_Mxy_sk;
len_col = 2*len_Mxy_sk + len_Mz_sk + 6;
M = zeros(len_row,len_col);


Nvec = [-1,1];
% Step 4: Assemble Matrix
for s=1:S_sk
    kappa_sk = kappas_sk(s);
    for id_n=1:2
        n = Nvec(id_n);
        for l = 1:kappa_sk
            for jj = 1:l
                snlj = idy_snlj(s,id_n,l,jj);
                M(snlj,firstIdx+snlj) = M(snlj,firstIdx+snlj) + csn_sk(s,n);
                if (jj<l)
                    snlj_next = idy_snlj(s,id_n,l,jj+1);
                    M(snlj,firstIdx+snlj_next) = M(snlj,firstIdx+snlj_next)+1;
                end
                if(l>1 && jj==l-1) 
                    M(snlj,end-ExNo) = M(snlj,end-ExNo) + by11snl(s,n,l); 
                    M(snlj,end-EyNo) = M(snlj,end-EyNo) + by21sl(s,l);
                end
                if(jj==l)
                    M(snlj,end-ExNo) = M(snlj,end-ExNo) + by12snl(s,n,l);
                    M(snlj,end-EyNo) = M(snlj,end-EyNo) + by22snl(s,n,l);
                end
            end
        end
    end
end


% Step 5: Jy
for s=1:S_sk
    kappa_sk = kappas_sk(s);
    for id_n=1:2
        n = Nvec(id_n);
        for l = 1:kappa_sk
            snl1 = idy_snlj(s,id_n,l,1);
            M(len_Mxy_sk,firstIdx+snl1) = M(len_Mxy_sk,firstIdx+snl1) + 1; 
            if l==1
                M(len_Mxy_sk,end-ExNo) = M(len_Mxy_sk,end-ExNo) + by11snl(s,n,l); 
                M(len_Mxy_sk,end-EyNo) = M(len_Mxy_sk,end-EyNo) + by21sl(s,l);
            end
        end
    end
end

M(len_Mxy_sk,end-EyNo) = M(len_Mxy_sk,end-EyNo) + by20_sk;

end