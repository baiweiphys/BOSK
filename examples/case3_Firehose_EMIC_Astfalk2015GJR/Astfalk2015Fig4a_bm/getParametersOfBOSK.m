% function getParametersOfBOSK
% Created on 2024.05.22 by BaiWei (baiwei13@mail.ustc.edu.cn)
% Modified on 2026.01.22 by BaiWei

clear all;
clc;

% add path
modules_path = '../../../src/SK_parallel';
addpath(modules_path);

params_with_unit;

%% input parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% J=2.1:  Huba2009, 2-pole
% J=2.2:  Martin1979, 2-pole, J=2, I=3
% J=3:    Martin1980, 3-pole, J=3, I=3
% J=4.1:  Martin1980, 4-pole, J=4, I=5 
% J=4.2:  new calculation, J=4, I=5
% J=8.1:  Ronnmark1982, 8-pole for Z function
% J=8.2:  J=8, I=8
% J=8.3:  J=8, I=10
% J=8.4:  optimized J=8 pole from Xie 2024
% J=10.1  J=10 (I=12,K=8) pole from Xie 2024
% J=10.2  J=10 (I=14,K=6) pole from Xie 2024
% J=12.1: J=12; I=16; 2014;
% J=12.2: J=12; I=16; 2018
% J=12.3: J=12; I=12;
% J=16.1: J=16; I=18; 
% J=16.2: J=16 (I=16,K=20) pole from Xie 2024 
% J=16.3: J=16 (J=24,I=8) pole from Xie 2024
% J=20:   J=20 (I=23,K=17) pole from Xie 2024
% J=24.1: (J=24,I=24) pole from BO code
% J=24.2: J=24 (I=24,K=24) pole from Xie 2024
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
J_opt = 8.1;

%%
% read input parameters
par = importdata('./bosk.in', ' ', 1); % read input parameters

B0 = 1.418927248801756e-04; % B0=5nT for solar wind
plasmaParams = getPlasmaParameters(B0,par,J_opt); 
% [S,Ns,index_pbk,index_bm,kappasz,kappasx,vtsz,vtsx,Tsz,Tsx,sgms,wps,wcs,us0,rhocs,lambdaDs] = getPlasmaPrameters(B0,par); 
ns0=par.data(:,3); % desity unit: m^-3
ne = ns0(1);

%%
% S = plasmaParams.S;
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
% betasz = [4.0,2.0];
% B0 = sqrt(2*mu0*kB.*ns0.*Tsz./betasz);
disp(['B0 = ', num2str(B0)]);

%%
betasz = 2*mu0*kB.*ns0.*Tsz./B0^2; % beta_para
betasx = 2*mu0*kB.*ns0.*Tsx./B0^2; % beta_perp

vA = B0/sqrt(mu0*sum(ms.*ns0)); % Alfven speed
vtez = vtsz(1)/sqrt(c2); % thermal velocity for electron

disp(['ne = ', num2str(ne,'%.6e'), ' m^-3']);
disp(['beta_para = ', num2str(betasz)]);
disp(['beta_perp = ', num2str(betasx)]);
disp(['Alfven speed: vA/c = ', num2str(vA/sqrt(c2),'%.4e')]);
disp(['vtez/c = ', num2str(vtez,'%.4e')]); % thermal velocity for electron
disp(['wpe/|wcs| = ',num2str(wps(1)./abs(wcs(1)),'%.2f')]);
