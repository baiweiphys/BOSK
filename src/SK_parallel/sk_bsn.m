function bsn = sk_bsn(s,n,kz,kappas,vtsz,As,wcs)
% @Description: Calculate the coefficients of bsn for the oblique 
% plasma waves with a SK distribution.
% @Filename: sk_bsn.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2025-01-06


bsn = n*wcs(s) - 1i*sqrt(kappas(s))*kz*vtsz(s)*(As(s) + 1.0);

end
