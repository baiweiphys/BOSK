function bz3 = sk_bz3(S,Ns,kappas,deltas,vtsz,vtsx,wps,us0)
% @Description: Calculate the coefficients of bz3 for the z-component of
% perpendicular plasma waves exhibiting a SK distribution.
% @Filename: sk_bz3.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2021-09-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-22

params_with_unit;

tmp = 0;


for s=1:S
    Nvector = -Ns(s):Ns(s);
    for idx_n=1:length(Nvector)
        % n = Nvector(idx_n);
        tmp = tmp + 1i*epsilon0*wps(s).^2 ...
            *(vtsx(s)^2 - deltas(s)*vtsz(s)^2 - deltas(s)*(2.0-1.0/kappas(s))*us0(s)^2)/vtsx(s)^2;
    end
end

bz3 = tmp;
              
end