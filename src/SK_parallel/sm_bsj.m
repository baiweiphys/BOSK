function bsj = sm_bsj(s,jj,J_opt,As_sm)
% @Description: Calculate the coefficients of bsj for the oblique 
% plasma wave model with SM distribution.
% @Filename: sm_bsj.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27


% J-pole
[bj,~] = func_Jpole(J_opt);

bsj = 0.5*bj(jj)*(As_sm(s)+1.0);

end