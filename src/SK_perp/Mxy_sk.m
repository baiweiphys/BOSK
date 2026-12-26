function M = Mxy_sk(S,Ns,wcs,bxy1sn,bxy2sn,MatrixNo)
% @Description: Compute the matrix Mxy_sk for the perpendicular 
% propagation plasma wave model with a SK distribution.
% @Filename: Mxy_sk.m
% @Date: 2021-09-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-06-23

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


SN = 2*sum(Ns) + S;
index = getIndexOfBlkMatrix_sk(S,Ns,MatrixNo);
FirstIndex = index(1)-1;

% create Matrix
SNp1 = SN+1;
len_row = SNp1 ;
len_col = 3*SNp1 + 6;
M = zeros(len_row,len_col);


for s=1:S
    Np1 = 2*Ns(s)+1;
    for idx_n=1:Np1
        Nvector=-Ns(s):Ns(s);
        n = Nvector(idx_n);
        sn = (s-1)*Np1 + idx_n;
        M(sn,FirstIndex+sn) = M(sn,FirstIndex+sn) + n*wcs(s);
        M(sn,end-ExNo) = M(sn,end-ExNo) + bxy1sn(s,n);
        M(sn,end-EyNo) = M(sn,end-EyNo) + bxy2sn(s,n);
    end
end

% for dJx or dJy
for s=1:S
    Np1 = 2*Ns(s)+1;
    for idx_n=1:Np1
        Nvector=-Ns(s):Ns(s);
        n = Nvector(idx_n);
        sn = (s-1)*Np1 + idx_n;
        M(SNp1,FirstIndex+sn) = M(SNp1,FirstIndex+sn) + n*wcs(s);
        M(SNp1,end-ExNo) = M(SNp1,end-ExNo) + bxy1sn(s,n);
        M(SNp1,end-EyNo) = M(SNp1,end-EyNo) + bxy2sn(s,n);
    end
end
