function by2 = sm_by2(S_sm,J,bsnj,csnj,wps,As_sm)
% @Description: Calculate the coefficients of by2 for the oblique 
% plasma wave model with a SM distribution.
% @Filename: sm_by2.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2025-12-27

params_with_unit;

coef1 = -1.0*sum(wps.^2.*As_sm);
coef2 = 0;
%
for s=1:S_sm
    Nvec = [-1,1];
    for idx_n=1:2
        n = Nvec(idx_n);
        for jj=1:J
            coef2 = coef2 + wps(s)^2*bsnj(s,n,jj)/csnj(s,n,jj);
        end
    end
end

by2 = 1i*epsilon0*(coef1 + coef2);

end