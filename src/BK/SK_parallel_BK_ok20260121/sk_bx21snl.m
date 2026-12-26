function bx21snl = sk_bx21snl(s,n,l,bsl,As_sk,wps)
% @Description: Calculate the coefficients of bx21snl for the x-component 
% in a SK plasma.
% @Filename: sk_bx21snl.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-05

params_with_unit;

bx21snl = epsilon0*wps(s).^2*n*(As_sk(s)+1.0)*bsl(s,l);

end