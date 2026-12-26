function bx22snl = sk_bx22snl(s,n,l,bsn,bsl,wps)
% @Description: Calculate the coefficients of bx22snl for the x-component 
% in a SK plasma.
% @Filename: sk_bx22snl.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

params_with_unit;

bx22snl = epsilon0*wps(s).^2*n*bsn(s,n)*bsl(s,l);

end