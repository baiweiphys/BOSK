function y = VDFx_sm(vx,beta,delta)
% The subtracted-Maxwellian velocity distribution function (VDF) 
% perpdicular to the magnetic field.


tmp1 = 1/pi;
tmp2 = (1-beta*delta)/(1-beta)*exp(-vx.^2);
tmp3 = (1-delta)/(1-beta)*exp(-vx.^2/beta);

y = tmp1.*(tmp2-tmp3);

% y  = tmp3;


