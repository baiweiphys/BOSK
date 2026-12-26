function bx11sl = sk_bx11sl(s,l,bsl,As,wps)
% @Description: Calculate the coefficients of bx11sl for the x-component 
% in a SK plasma.
% @Filename: sk_bx11sl.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

params_with_unit;

bx11sl = -1i*epsilon0*wps(s).^2*(1.0+As(s))*bsl(s,l);

end