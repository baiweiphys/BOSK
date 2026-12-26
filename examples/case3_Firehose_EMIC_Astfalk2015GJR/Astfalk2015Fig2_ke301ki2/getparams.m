% calculate parameters for fig1 of DIS-K 

clear all;
clc;

B0 = 0.1; % B0=5nT for solar wind

modules_path = '../../../src/SK_parallel';
addpath(modules_path);
par = importdata('./bosk.in', ' ', 1); % read input parameters
params_with_unit;
J_opt = 8.1;
plasmaParams = getPlasmaParameters(B0,par,J_opt); 

%%
S = plasmaParams.S;
index_sk = plasmaParams.index_sk;
index_sm = plasmaParams.index_sm;
kappas = plasmaParams.kappas;
ms = plasmaParams.ms;
ns0 = plasmaParams.ns0;
vtsz = plasmaParams.vtsz;
vtsx = plasmaParams.vtsx;
Tsz = plasmaParams.Tsz;
Tsx = plasmaParams.Tsx;
wps = plasmaParams.wps;
wcs = plasmaParams.wcs;
us0 = plasmaParams.us0;
rhocs = plasmaParams.rhocs;
lambdaDs = plasmaParams.lambdaDs;

%%
for s=1:S
    ms(s)=par.data(s,2)*me; % mass
    ns0(s)=par.data(s,3); % desity unit: m^-3
    Ts_parallel(s) = par.data(s,4)*qe/kB; % parallel temperature, unit: eV -> K
    Ts_perp(s) = par.data(s,5)*qe/kB; % perp temperature, unit: eV -> K
end
ne0 = ns0(1);
me = ms(1);
wce = wcs(1);
wpe = wps(1);

betas_para = 2*mu0*kB.*ns0.*Ts_parallel./B0^2; % beta_para
betas_perp = 2*mu0*kB.*ns0.*Ts_perp./B0^2; % beta_perp
vA = B0/sqrt(mu0*sum(ms.*ns0)); % Alfven speed
%
disp(['beta_para = ', num2str(betas_para)]);
disp(['beta_perp = ', num2str(betas_perp)]);
disp(['Alfven speed = ', num2str(vA/sqrt(c2),'%.3e')]);
disp(['wpe/wce = ', num2str(wps(1)/wcs(1))]);
disp(['Te_perp/Te_para = ', num2str(Ts_perp(1)/Ts_parallel(1))]);




