function bx1sn = sk_bx1sn(s,n,kappas,betas,deltas,wps,lambdas,EPS0)
% @Description: Calculate the coefficients of bx1sn for the x-component of
% perpendicular plasma waves exhibiting a SK distribution.
% @Filename: sk_bx1sn.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2021-09-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-22

% example:
% funcS = @(Jnum,dJnum,num,den,betas) funcS_sk(n,kappas,lambdas,betas,Jnum,dJnum,num,den,EPS0)
% S1_sk = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,1);
% S2_sk = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,beta_sk);
% S3_sk = funcS(2,0,1,1.5,1)
% S4_sk = funcS(2,0,1,1.5,beta_sk)
% S5_sk = funcS(1,1,2,1.5,1)
% S6_sk = funcS(0,2,3,1.5,1)

funcS = @(p1,p2,p3,p4,beta_sk) funcS_sk(n,kappas(s),lambdas(s),beta_sk,p1,p2,p3,p4,EPS0);
S3 = funcS(2,0,1,1.5,1);

params_with_unit;

tmp = (1.0 - deltas(s)*(1.0+betas(s)))/betas(s);

bx1sn = -1i*epsilon0*wps(s).^2*n^2/lambdas(s)^2*S3*tmp;

end
