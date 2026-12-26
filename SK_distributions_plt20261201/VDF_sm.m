function y = VDF_sm(vz,vx,us0,beta,delta)
% The subtracted-Maxwellian velocity distribution function (VDF) 

tmp1 = 1/sqrt(pi^3);
tmp2 = exp(-(vz-us0)^2);
tmp3 = (1-beta*delta)/(1-beta)*exp(-vx.^2);
tmp4 = (1-delta)/(1-beta)*exp(-vx.^2/beta);

y = tmp1.*tmp2.*(tmp3 - tmp4);
