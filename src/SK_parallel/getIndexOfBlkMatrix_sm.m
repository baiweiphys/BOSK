function idx = getIndexOfBlkMatrix_sm(S_sm,J,MatrixNo)
% @Description: To obtain the index of a subblock matrix within a composite 
% matrix that exhibits a SM plasma distribution.
% @Filename: getIndexOfBlkMatrix_sm.m
% @Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27


len_Mx_sm = 2*S_sm*J + 1;
len_My_sm = 2*S_sm*J + 1;
len_Mz_sm = S_sm*J + 1;


switch MatrixNo
    case 1
        idx = 1:len_Mx_sm; % for Mx_sm
    case 2
        idx = len_Mx_sm+1:len_Mx_sm+len_My_sm; % for My_sm
    case 3
        idx =  len_Mx_sm+len_My_sm+1:len_Mx_sm+len_My_sm+len_Mz_sm; % for Mz_sm
    otherwise 
        disp('The SM MatrixNo must be an integer in the range 1 to 3');
end
