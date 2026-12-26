function funcS = funcS_sk(n,kappa_sk,lambda_sk,beta_sk,p1,p2,p3,p4,EPS0)
% @Description: Compute the integral of funcS_sk for SK model.
% @Filename: funcS_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Created: 2025-11-20
% @Changelog:
% 2026-02-21: Initial version of funcS_sk with optimized numerical integration and Bessel function handling.

% example:
% funcS = @(Jnum,dJnum,num,den,betas) funcS_sk(n,kappas,lambdas,betas,Jnum,dJnum,num,den,EPS0)
% S1_sk = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,1);
% S2_sk = kappas(s)/(kappas(s)+0.5)*funcS(2,0,1,0.5,beta_sk);
% S3_sk = funcS(2,0,1,1.5,1)
% S4_sk = funcS(2,0,1,1.5,beta_sk)
% S5_sk = funcS(1,1,2,1.5,1)
% S6_sk = funcS(0,2,3,1.5,1)

% Jnum: the Jnum-th power of Bessel function
% Jpnum: the Jpnum-th power of the derivative of Bessel function
% num: numerator number
% den: denominator number


Jn = @(x) besselj(n,x);
dJn = @(x) -0.5*besselj(n+1,x) + 0.5*besselj(n-1,x);

xmin = 0;
% xmax = 30;
xmax = Inf;
%
% reltol=1e-14; 
% abstol=1e-10;

% During the calculation process, eps0 is introduced to 
% prevent the denominator from reaching zero.
eps0 = eps; 
% eps0 = 0.0;

%
if lambda_sk > EPS0
    S0 = (kappa_sk.^2-0.25)./kappa_sk.^2;
    integrand = @(x) (x+eps0).^p3.*Jn(x).^p1.*dJn(x).^p2...
            ./((1+0.5*x.^2/lambda_sk/kappa_sk./beta_sk).^(kappa_sk+p4));
    tmp_int = integral(integrand,xmin,xmax);
    % tmp_int = integral(tmp,xmin,xmax,'RelTol',reltol,'AbsTol',abstol);
    % tmp_int = quadgk(tmp,xmin,xmax);
    % tmp_int = quadgk(tmp,xmin,xmax,'MaxIntervalCount', 2000);
    funcS = S0*tmp_int;
else
    S0 = (kappa_sk.^2-0.25)./kappa_sk^2 * (sqrt(2*lambda_sk)).^(p3+1.0);
    integrand = @(x) (x+eps0).^p3 ...
            .*Jn(x*sqrt(2*lambda_sk)).^p1.*dJn(x*sqrt(2*lambda_sk)).^p2 ...
            ./((1+x.^2/kappa_sk/beta_sk).^(kappa_sk+p4));
    tmp_int = integral(integrand,xmin,xmax/sqrt(2*lambda_sk));
    % tmp_int = integral(tmp,xmin,xmax/sqrt(2*lambda),'RelTol',reltol,'AbsTol',abstol);
    % tmp_int = quadgk(tmp,xmin,xmax/sqrt(2*lambda));
    % tmp_int = quadgk(tmp,xmin,xmax/sqrt(2*lambda),'MaxIntervalCount', 2000);
    funcS = S0*tmp_int;
end
