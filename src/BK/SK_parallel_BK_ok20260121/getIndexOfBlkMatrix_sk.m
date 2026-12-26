function idx = getIndexOfBlkMatrix_sk(kappas_sk,MatrixNo)
% @Description: To obtain the index of a subblock matrix within a composite 
% matrix that exhibits a SK plasma distribution.
% @Filename: getIndexOfBlkMatrix_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-08-11
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-05


len_SNLJ = sum(kappas_sk .* (kappas_sk+1));
len_SLJ = sum(kappas_sk .* (kappas_sk+3)/2);
len_Mx_sk = len_SNLJ + 1; 
len_My_sk = len_SNLJ + 1;
len_Mz_sk = len_SLJ + 1;

switch MatrixNo
    case 1
        idx = 1:len_Mx_sk; % for dJx of SK
    case 2
        idx = len_Mx_sk+1:len_Mx_sk+len_My_sk;  % for dJy of SK
    case 3
        idx = len_Mx_sk+len_My_sk+1:len_Mx_sk+len_My_sk+len_Mz_sk; % for dJz of SK     
    otherwise 
        disp("The SK MatrixNo must be an integer in the range 1 to 3.");
end


