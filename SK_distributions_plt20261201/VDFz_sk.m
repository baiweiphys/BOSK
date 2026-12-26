function y = VDFz_sk(vz,kappas,us0)
% The subtracted-kappa distribution function (VDF) parallel 
% to the magnetic field.

tmp1 = 1/sqrt(pi*kappas^3);
tmp2 = exp(gammaln(kappas+1)-gammaln(kappas-0.5));
tmp3 = (1 + (vz-us0).^2/kappas).^(-kappas);
y = tmp1.*tmp2.*tmp3;
