function by1snj = sm_by1snj(s,n,jj,bsj,bsnj,csnj,wps)
% @Description: Calculate the coefficients of by1snj for the oblique 
% plasma wave model with a SM distribution.
% @Filename: sm_by1snj.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

params_with_unit;

by1snj = -1*epsilon0*wps(s)^2*n*(bsj(s,jj) + bsnj(s,n,jj)/csnj(s,n,jj));

end