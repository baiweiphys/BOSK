function csnj = sm_csnj(s,n,jj,J_opt,kz,vtsz,wcs,us0)
% @Description: Calculate the coefficients for the oblique plasma 
% wave model with a SM distribution.
% @Filename: SM_csnj.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

% J-pole
[~,cj] = func_Jpole(J_opt);

csnj = n*wcs(s) + kz*us0(s) + cj(jj)*kz*vtsz(s);

end
