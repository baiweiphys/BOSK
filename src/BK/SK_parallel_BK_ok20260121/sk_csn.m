function csn = sk_csn(s,n,kz,kappas,vtsz,wcs,us0)
% @Description: Calculate the coefficients of csn(s) for the oblique plasma 
% waves with a SK distribution.
% @Filename: sk_csn.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-06

csn = n*wcs(s) + kz*us0(s) -1i*sqrt(kappas(s))*kz*vtsz(s);
