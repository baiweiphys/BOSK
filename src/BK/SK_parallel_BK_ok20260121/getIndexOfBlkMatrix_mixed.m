function idx = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,MatrixNo)
% @Description: To obtain the index of a subblock matrix within a composite 
% matrix that exhibits a mixed plasma distribution of SK and SM.
% @Filename: getIndexOfBlkMatrix_mixed.m
% @Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
% @Date: 2023-10-16
% @LastEditors: Bai Wei
% @LastEditTime: 2026.01.21


% for SK matrix 
len_SNLJ = sum(kappas_sk .* (kappas_sk+1));
len_SLJ = sum(kappas_sk .* (kappas_sk+3)/2);
len_Mx_sk = len_SNLJ + 1; 
len_My_sk = len_SNLJ + 1;
len_Mz_sk = len_SLJ + 1;

% for SM matrix 
len_Mx_sm = 2*S_sm*J + 1;
len_My_sm = 2*S_sm*J + 1;
len_Mz_sm = S_sm*J + 1;

% The indices 1 to 3 correspond to SK matrix
% The indices 4 to 6 correspond to SM matrix
switch MatrixNo
    case 1
        idx = 1:len_Mx_sk; % for dJx of SK
    case 2
        idx = len_Mx_sk+1:len_Mx_sk+len_My_sk; % for dJy of SK
    case 3
        idx = len_Mx_sk+len_My_sk+1:len_Mx_sk+len_My_sk+len_Mz_sk; % for dJz of SK
    case 4
        idx = len_Mx_sk+len_My_sk+len_Mz_sk+1:len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm; % for dJx of SM
    case 5
        idx = len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+1:len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+len_My_sm; % for dJy of SM
    case 6
        idx = len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+len_My_sm+1:len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+len_My_sm+len_Mz_sm; % for dJz of SM
    otherwise 
        disp("The mixed MatrixNo must be an integer in the range 1 to 6.");
end
