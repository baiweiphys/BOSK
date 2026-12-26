function y = VDFx_sk(vx,kappa,beta,delta)
% The subtracted-kappa distribution function (VDF) perpdicular
% to the magnetic field.

tmp1 = (kappa-0.5)/kappa/pi;
tmp2 = (1-beta*delta)/(1-beta)*(1 + vx.^2/kappa).^(-kappa-0.5);
tmp3 = (1-delta)/(1-beta)*(1 + vx.^2/beta/kappa).^(-kappa-0.5);

y = tmp1.*(tmp2 - tmp3);
