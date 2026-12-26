function y = VDF_sk(vz,vx,kappa,us0,beta,delta)
% The subtracted-kappa distribution function (VDF)

tmp1 = 1/sqrt(pi^3*kappa^3);
tmp2 = exp(gammaln(kappa+1)-gammaln(kappa-0.5));
tmp3 = (1-beta*delta)/(1-beta)*(1 + (vz-us0).^2/kappa + vx.^2/kappa).^(-kappa-1.0);
tmp4 = (1-delta)/(1-beta)*(1 + (vz-us0).^2/kappa + vx.^2/kappa/beta).^(-kappa-1.0);

y = tmp1.*tmp2.*(tmp3 - tmp4);
