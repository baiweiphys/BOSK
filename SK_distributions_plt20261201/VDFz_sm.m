function y = VDFz_sm(vz,us0)
% The subtracted-Maxwellian velocity distribution function (VDF) 
% parallel to the magnetic field.


% tmp1 = 1/sqrt(pi)/vtz_bm;
tmp1 = 1/sqrt(pi);
tmp2 = exp(-(vz-us0).^2);

y = tmp1*tmp2;
