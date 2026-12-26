function M = Mxy_pbk(S_pbk,Ns_pbk,kappasz_pbk,csn_pbk, ...
                    bxy11snl,bxy21snl,bxy31snl, ...
                    bxy12snl,bxy22snl,bxy32snl, ...
                    bxy33snl,bx10_by20, ...
                    MatrixNo,ExNo,EyNo,EzNo,ExyNo)
% @Description: To obtain matrix Mxy_pbk for loss-cone PBK plasmas 
% in x- or y-direction.
% @Filename: Mxy_pbk.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-08-12
% @LastEditors: Bai Wei
% @LastEditTime: 2025.12.12



% Step 0
index_Mpbk = @(s,idx_n,l,j) SNLJmap2oneDim(Ns_pbk,kappasz_pbk,s,idx_n,l,j);
%
maxKappa = max(kappasz_pbk) + 1;
maxN = max(Ns_pbk);
index_cache = zeros(S_pbk, 2*maxN+1, maxKappa+1, maxKappa+1, 'int32');
%
for s = 1:S_pbk
    kappaz_pbk = kappasz_pbk(s);
    N_pbk = Ns_pbk(s);
    nIdxCount = 2*N_pbk + 1;
    for idx_n = 1:nIdxCount
        for l = 1:(kappaz_pbk+1)
            for jj = 1:(l+1)
                index_cache(s, idx_n, l, jj) = index_Mpbk(s, idx_n, l, jj);
            end
        end
    end
end
index_local = index_cache;


% Step 1: Obtain the dimensions of submatrix Mpbk.
len_Mpbk = getLen_SNLJmap2oneDim(S_pbk,Ns_pbk,kappasz_pbk)+1;

% Step 2: Create Matrix
index_BlkMatrix = getIndexOfBlkMatrix_pbk(S_pbk,Ns_pbk,kappasz_pbk,MatrixNo);
firstIndex = index_BlkMatrix(1)-1;
len_row = len_Mpbk;
len_col = 3*len_Mpbk + 6;
M = zeros(len_row,len_col);
%
ncols = size(M,2);
Ex_col = ncols - ExNo;
Ey_col = ncols - EyNo;
Ez_col = ncols - EzNo;
Exy_col = ncols - ExyNo;


% Step 3: Assemble Matrix
for s=1:S_pbk
    kappaz_pbk = kappasz_pbk(s);
    N_pbk = Ns_pbk(s);
    Nvec = -N_pbk:N_pbk;
    for idx_n=1:(2*N_pbk+1)
        n = Nvec(idx_n);
        for l = 1:kappaz_pbk+1
            for jj = 1:l+1
                snlj = index_local(s,idx_n,l,jj);
                M(snlj,firstIndex+snlj) = M(snlj,firstIndex+snlj) + csn_pbk(s,n); 
                if(jj<l+1) 
                    % snljp1 = index_local(s,idx_n,l,jj+1);
                    M(snlj,firstIndex+snlj+1) = M(snlj,firstIndex+snlj+1)+1;
                end
                if (jj==l)
                    if (l<=kappaz_pbk)
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bxy33snl(s,n,l+1);  
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bxy11snl(s,n,l); 
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bxy21snl(s,n,l);
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bxy31snl(s,n,l);
                    elseif (l==kappaz_pbk+1)
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bxy11snl(s,n,l); 
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bxy21snl(s,n,l);
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bxy31snl(s,n,l);
                    end
                elseif (jj==l+1)
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bxy12snl(s,n,l); 
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bxy22snl(s,n,l);
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bxy32snl(s,n,l);
                end
            end
        end
    end
end


% Step 4: Jx or Jy
for s=1:S_pbk
    kappaz_pbk = kappasz_pbk(s);
    N_pbk = Ns_pbk(s);
    for idx_n=1:(2*N_pbk+1)
        for l = 1:kappaz_pbk+1
            snl1 = index_local(s,idx_n,l,1);
            M(len_Mpbk,firstIndex+snl1) = M(len_Mpbk,firstIndex+snl1) + 1; 
        end
    end
end

% for x-dirction: ExyNo = ExNo
% M(len_subMpbk,end-ExNo) = M(len_subMpbk,end-ExNo) + bx10;
% for y-dirction:  ExyNo = EyNo
% M(len_subMpbk,end-EyNo) = M(len_subMpbk,end-EyNo) + by20;
M(len_Mpbk,Exy_col) = M(len_Mpbk,Exy_col) + bx10_by20;

end
