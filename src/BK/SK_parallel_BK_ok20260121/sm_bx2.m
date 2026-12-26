function bx2 = sm_bx2(S_sm,J,bsnj,csnj,wps)
% @Description: Calculate the coefficients of bx2 for the oblique 
% plasma wave model with a SM distribution.
% @Filename: sm_bx2.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-09-03
% @LastEditors: Bai Wei
% @LastEditTime: 2025-02-13

params_with_unit;

coef = 0;
for s=1:S_sm
    Nvec = [-1,1];
    for idx_n=1:2
        n = Nvec(idx_n);
        for jj=1:J
            coef = coef + wps(s)^2*n*bsnj(s,n,jj)/csnj(s,n,jj);
        end
    end
end

bx2 = -1.0*epsilon0*coef;

end