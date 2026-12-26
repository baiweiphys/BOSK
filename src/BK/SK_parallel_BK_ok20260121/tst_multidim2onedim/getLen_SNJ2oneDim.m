function len = getLen_SNJ2oneDim(S_sm,J,idx_xyz)
% @Description: Calculate the len of 1-dimensional SM array 
% corresponding to the given parameters (S_sm,J)
% @Filename: getLen_SNJ2oneDim.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-02-06
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

if (idx_xyz==1 || idx_xyz==2)
    len = 2*S_sm*J;
elseif idx_xyz==3
    len = S_sm*J;
end