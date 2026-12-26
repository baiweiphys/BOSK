function bx12snl = sk_bx12snl(s,n,l,bsn,bsl,wps)
% @Description: Calculate the coefficients of bx12snl for the x-component 
% in a SK plasma.
% @Filename: sk_bx12snl.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-05

params_with_unit;

bx12snl = -1i*epsilon0*wps(s).^2*bsn(s,n)*bsl(s,l);

end