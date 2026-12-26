function bz3sn = sk_bz3sn(s,n,kappas,betas,deltas,vtsz,vtsx,wps,lambdas,us0,EPS0)
% @Description: Calculate the coefficients of bz3sn for the z-component of
% perpendicular plasma waves exhibiting a SK distribution.
% @Filename: sk_bz3sn.m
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
S1 = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,1);
S2 = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,betas(s));
S3 = funcS(2,0,1,1.5,1);
S4 = funcS(2,0,1,1.5,betas(s));

params_with_unit;

tmp1 = (1.0 - betas(s)*deltas(s))/(1.0-betas(s));
tmp2 = (1.0 - deltas(s))/betas(s)/(1.0-betas(s));
tmp0 = 1i*epsilon0*wps(s).^2/lambdas(s)*vtsz(s)^2/vtsx(s)^2;

bz3sn = tmp0*( ...
        tmp1*(S1 + 2.0*us0(s)^2/vtsz(s)^2*S3) ...
       -tmp2*(S2 + 2.0*us0(s)^2/vtsz(s)^2*S4));

end
