function M = Mz_pbk(S_pbk,Ns_pbk,kappasz_pbk,csn_pbk, ...
                    bz11snl,bz21snl,bz31snl, ...
                    bz13snl,bz23snl,bz33snl, ...
                    bz12snl,bz22snl,bz32snl, ...
                    bz34snl,by20,MatrixNo,ExNo,EyNo,EzNo)
% @Description: To obtain matrix Mz_pbk for loss-cone PBK plasmas 
% in z-direction.
% @Filename: Mz_pbk.m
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


% Step 1:  Obtain the dimensions of matrix Mzpbk.
len_Mpbk = getLen_SNLJmap2oneDim(S_pbk,Ns_pbk,kappasz_pbk) + 1;


% Step 2: create Matrix
index_BlkMatrix = getIndexOfBlkMatrix_pbk(S_pbk,Ns_pbk,kappasz_pbk,MatrixNo);
firstIndex = index_BlkMatrix(1)-1;
%
len_row = len_Mpbk;
len_col = 3*len_Mpbk + 6;
M = zeros(len_row,len_col);
%
ncols = size(M,2);
Ex_col = ncols - ExNo;
Ey_col = ncols - EyNo;
Ez_col = ncols - EzNo;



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
                    % snljp1 = index_Mpbk(s,idx_n,l,jj+1);
                    M(snlj,firstIndex+snlj+1) = M(snlj,firstIndex+snlj+1)+1;
                end
                if (jj==l)
                    if (l<=kappaz_pbk-1)
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bz34snl(s,n,l+2); 
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bz13snl(s,n,l+1); 
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bz23snl(s,n,l+1);
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bz33snl(s,n,l+1);
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bz11snl(s,n,l);
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bz21snl(s,n,l);
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bz31snl(s,n,l);
                    elseif (l==kappaz_pbk)
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bz13snl(s,n,l+1); 
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bz23snl(s,n,l+1); 
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bz33snl(s,n,l+1);
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bz11snl(s,n,l);
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bz21snl(s,n,l);
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bz31snl(s,n,l);
                    elseif (l==kappaz_pbk+1)
                        M(snlj,Ex_col) = M(snlj,Ex_col) + bz11snl(s,n,l);
                        M(snlj,Ey_col) = M(snlj,Ey_col) + bz21snl(s,n,l);
                        M(snlj,Ez_col) = M(snlj,Ez_col) + bz31snl(s,n,l);
                    end
                elseif (jj==l+1)
                    M(snlj,Ex_col) = M(snlj,Ex_col) + bz12snl(s,n,l); 
                    M(snlj,Ey_col) = M(snlj,Ey_col) + bz22snl(s,n,l); 
                    M(snlj,Ez_col) = M(snlj,Ez_col) + bz32snl(s,n,l); 
                end
            end
        end
    end
end


% step 4: jxyz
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

% for z-dirction:
% by20 = 1i*\epsilon_0*sum_{s}\omega_{ps}^2
M(len_Mpbk,Ez_col) = M(len_Mpbk,Ez_col) + by20;

end
