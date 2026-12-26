function bx1snj = sm_bx1snj(s,n,jj,bsj,bsnj,csnj,wps)
% @Description: Calculate the coefficients of bx1snj for the oblique 
% plasma wave model with a SM distribution.
% @Filename: sm_bx1snj.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

params_with_unit;

bx1snj = -1i*epsilon0*wps(s)^2*(bsj(s,jj) + bsnj(s,n,jj)/csnj(s,n,jj));

end