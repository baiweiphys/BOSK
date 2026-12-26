function len = getSizeOfAllMatrix(J,index_sk,index_sm,kappas)
% @Description: To obtain the size of the complete matrix.
% @Filename: getSizeOfAllMatrix.m
% @Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
% @Date: 2024-09-20
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-12

S_sk = sum(index_sk);
S_sm = sum(index_sm);

kappas_sk = kappas(index_sk);

if S_sm==0
    tmp_sk = getIndexOfBlkMatrix_sk(kappas_sk,3);
    len = tmp_sk(end) + 6;
elseif S_sk==0
    tmp_sm = getIndexOfBlkMatrix_sm(S_sm,J,3);
    len = tmp_sm(end) + 8;
else       
    tmp_mixed = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,6);
    len = tmp_mixed(end) + 8;
end
