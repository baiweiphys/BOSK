function bzsj = sm_bzsj(s,jj,kz,J_opt,csnj,wps,vtsz)
% @Description: Calculate the coefficients of bzsj for the oblique 
% plasma wave model with a SM distribution.
% @Filename: sm_bzsj.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-05

params_with_unit;

% J-pole
[bj,cj] = func_Jpole(J_opt);

bzsj = -2i*epsilon0*wps(s)^2*bj(jj)*cj(jj)*csnj(s,0,jj)/kz/vtsz(s);


end