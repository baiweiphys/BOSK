function bx10 = sk_bx10(As,wps)
% @Description: Calculate the coefficients of bx10 for the x-component 
% in a SK distribution.
% @Filename: sk_bx10.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2025-12-27
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

params_with_unit;


bx10 = -1i*epsilon0*sum(wps.^2.*As);
% disp(["size(bx10)=",size(bx10)]);

end