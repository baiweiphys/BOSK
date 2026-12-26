function bsnj = sm_bsnj(s,n,jj,J_opt,kz,As_sm,wcs,us0)
% @Description: Calculate the coefficients of bsnj for the oblique 
% plasma wave model with SM distribution.
% @Filename: sm_bsnj.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27


% J-pole
[bj,~] = func_Jpole(J_opt);

bsnj = -0.5*bj(jj)*kz*us0(s)*(As_sm(s)+1.0) -0.5*bj(jj)*n*wcs(s)*As_sm(s);

end