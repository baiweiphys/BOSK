function bzsl = sk_bzsl(s,l,bsl,wps)
% @Description: Calculate the coefficients of bzsl for the z-component 
% in a SK plasma.
% @Filename: sk_bzsl.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

params_with_unit;

bzsl = -2i*l*epsilon0*wps(s).^2*bsl(s,l);

end