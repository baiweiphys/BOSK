function bsl = sk_bsl(s,l,kz,kappas,vtsz)
% @Description: Calculate the coefficients of bsl for the oblique 
% plasma waves with a SK distribution.
% @Filename: sk_bsl.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-06

% Use gammaln to avoid factorial overflow
log_bsl = gammaln(kappas(s)+1) + gammaln(2*kappas(s)-l) ...
    - gammaln(2*kappas(s)+1) - gammaln(kappas(s)-l+1)  ...
    +(l-1)*log(2i*sqrt(kappas(s))*kz*vtsz(s));

bsl = (-2.0*kappas(s)+1.0)*exp(log_bsl);

end