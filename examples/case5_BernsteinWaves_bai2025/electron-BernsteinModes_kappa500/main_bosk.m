% @Description: The model's main algorithm employs a hybrid distribution 
% function to integrate the subtracted-kappa, subtracted-Maxwellian, 
% and mixed distributions for a comprehensive plasma description.
% @Filename: main_bosk.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-08-1
% @LastEditors: Bai Wei
% @LastEditTime: 2026.01.29

close all;
clear;
% clc;

% format long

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

%
sp = 0; % sp=0: 'eig()'; sp=1: sparse 'eigs()'; sp>1: Computing Eigenvalues with 'gpuArray' and 'eig()'.
B0 = 5.5e-2;  % background magnetic field in z direction 
nk = 100;
kk0 = linspace(1e-3,10,nk);

%
par = importdata('./bosk.in', ' ', 1); % read input parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPT - Propagation direction option.
% For a subtracted-kappa plasma, choose:
% 1 : Parallel propagation (k || B0)
% 2 : Perpendicular propagation (k ⟂ B0)
opt = 2;
%
EPS0 = 1.0e-1;
switch opt
    case 1
        % Parallel propagation (k || B0)
        modules_path = '../../../src/SK_parallel';
        addpath(modules_path);
        plasmaParams = getPlasmaParameters(B0,par,J_opt); 
        if sum(plasmaParams.index_sm)==0
            solver = @(kx,kz) solver_sk(kx,kz,plasmaParams,sp);
        elseif sum(plasmaParams.index_sk)==0
            solver = @(kx,kz) solver_sm(kx,kz,plasmaParams,sp);
        else
            solver = @(kx,kz) solver_mixed(kx,kz,plasmaParams,sp);
        end
    case 2
        %Perpendicular propagation (k ⟂ B0)
        modules_path = '../../../src/SK_perp';
        addpath(modules_path);
        plasmaParams = getPlasmaParameters(B0,par,J_opt); 
        solver = @(kx,kz) solver_perp_sk(kx,kz,plasmaParams,sp,EPS0);
end

if opt==1
    theta = 0.0;
elseif opt==2
    theta = pi/2.0;
end

params_with_unit;

%% Input parameters
S = plasmaParams.S;
index_sk = plasmaParams.index_sk;
index_sm = plasmaParams.index_sm;
kappas = plasmaParams.kappas;
vtsz = plasmaParams.vtsz;
vtsx = plasmaParams.vtsx;
Tsz = plasmaParams.Tsz;
Tsx = plasmaParams.Tsx;
wps = plasmaParams.wps;
wcs = plasmaParams.wcs;
us0 = plasmaParams.us0;
ms = plasmaParams.ms;
ns0 = plasmaParams.ns0;
rhocs = plasmaParams.rhocs;
lambdaDs = plasmaParams.lambdaDs;

%%%
% kDs = 1./lambdaDs;

% Thermal speed of the sth component is vs = (Tsparallel/ms)^0.5;
% vs = (kB*Tsz./ms).^0.5;

% gyroradius of the ion is ai = vi/Omegai*(Tiperp/Tiparallel)^0.5;
% ai = vs(1)/wcs(1)*sqrt(Tsx(1)/Tsz(1));

% wn=wps(1);
% kn=kDs(1);


%%
% indexRoot = 1:20;

% The complex perturbed and polarization quantities, such as dEx et al. as bellow
% pola(1,:)=dEx;
% pola(2,:)=dEy;
% pola(3,:)=dEz;
% pola(4,:)=dBx;
% pola(5,:)=dBy;
% pola(6,:)=dBz;
% pola(7,:)=dUE;
% pola(8,:)=dUB;
% pola(9,:)=dUE./(dUE+dUB); % UE/(UE+UB)
% pola(10,:)=dExs./dEs; % Ex^2/E^2
% pola(11,:)=dEys./dEs; % Ey^2/E^2
% pola(12,:)=dEzs./dEs; % Ez^2/E^2=E_parallel^2/E^2
% pola(13,:)=kdotdEs./kdEs; % |k dot E|^2/(k^2 * |E|^2)
% pola(14,:)=kdotdEs./(kdotdEs+kcrossdEs); % |k dot E|^2 / ( kdotE + |k cross E|^2 )
% pola(15,:)=dBxs./dBs; % Bx^2/B^2
% pola(16,:)=dBys./dBs; % By^2/B^2
% pola(17,:)=dBzs./dBs; % Bz^2/B^2=B_parallel^2/B^2
% pola(18,:)=epsilonB; % ellipticity
% pola(19,:)=thetaB; % angle of B major axis
% pola(20,:)=absalphaB; % |By/Bx|
% pola(21,:)=phiB; % angle(By/Bx)
% pola(22,:)=dJx;
% pola(23,:)=dJy;
% pola(24,:)=dJz;
% N_dEB = 24;  % Total number of complex perturbed and polarization quantities.

%%
tic;
for ik = 1:nk
    if(mod(ik,nk/5) == 0)
        fprintf('Progress: %2.1f%%\n',ik/nk*100);
    end
    %
    k = kk0(ik)/rhocs(1);
    kx = k*sin(theta); % perpendicular to the magnetic B0
    kz = k*cos(theta); % parallel to the magnetic B0
    [w,eigVec] = solver(kx,kz);
    % [eigenVector,w] = double(solver(kx,kz,theta));
    % Pola(1:N_dEB,ik,ith,indexRoot) = calculate_Polarization(w,eigVec,kx,kz,Ns,index_pbk,index_bm,kappasz,J,indexRoot);
    ww(ik,:) = w;
    www(ik,1,:) = w;
end
runtime = toc;
display_runtime(runtime);
fprintf('=====\n');
% fprintf('\n=====\n');
rmpath(modules_path); % Remove folders from search path
%
kk = kk0/rhocs(1);
kkx = kk*sin(theta); % perpendicular to the magnetic B0
kkz = kk*cos(theta); % parallel to the magnetic B0

%%
for s=1:S
    ms(s)=par.data(s,2)*me; % mass
    ns0(s)=par.data(s,3); % desity unit: m^-3
    Tsz(s) = par.data(s,4)*qe/kB; % parallel temperature, unit: eV -> K
    Tsx(s) = par.data(s,5)*qe/kB; % perp temperature, unit: eV -> K
end

betasz = 2*mu0*kB.*ns0.*Tsz./B0^2; % beta_para
betasx = 2*mu0*kB.*ns0.*Tsx./B0^2; % beta_perp
vA = B0/sqrt(mu0*sum(ms.*ns0)); % Alfven speed
%
disp(['betaz = ', num2str(betasz)]);
disp(['betax = ', num2str(betasx)]);
disp(['Alfven speed: vA/c = ', num2str(vA/sqrt(c2))]);

%% Save data
% Create a new data folder if it doesn't exist
currentPath = pwd;
foldername = 'output';
run('../../../tools/createDateFile(currentPath,foldername)');
fname = ['./',foldername,'/boskData_ke500.mat'];
% fname = ['./',foldername,'/boskData.mat'];
save(fname,'par','kk0','kkz','ww','www','wps','wcs','lambdaDs','rhocs','runtime');

%% Load data
foldername = 'output';
fname = ['./',foldername,'/boskData_ke500.mat'];
% fname = ['./',foldername,'/boskData.mat'];
load(fname);
real_w = real(ww);
imag_w = imag(ww);

% for ik=1:length(kk0)
%     Pola_ik(1:N_dEB,ik,:) = Pola(1:N_dEB,ik,1,:);
% end

%% plot all roots
h=figure('unit','normalized','Position',[0.01 0.45 0.5 0.6],'DefaultAxesFontSize',20);
% hold on;
plot(kk0,real_w(:,1:end)/abs(wcs(1)),'r.','markersize',8);
ylabel('\omega_r/\omega_{ce}');
xlabel('k\rho_{ce}');
grid on;
xlim([0 10]);
ylim([0 100]);

%
h=figure('unit','normalized','Position',[0.01 0.45 0.5 0.6],'DefaultAxesFontSize',20);
% hold on
plot(kk0,imag_w(:,1:end)/abs(wcs(1)),'r.','markersize',15);
ylabel('\gamma/\omega_{ce}');
xlabel('k\rho_{ce}');
grid on;
xlim([0 10]);
% ylim([0.0,1e-13]);

%% plot the selected roots
rootNo = 1:30;
h=figure('unit','normalized','Position',[0.01 0.45 0.5 0.6],'DefaultAxesFontSize',15);
subplot(2,1,1);
plot(kk0,real_w(:,rootNo)/abs(wcs(1)),'k.','markersize',15);
ylabel('\omega_r/\omega_{ce}');
xlabel('k\rho_{ce}');
% xlim([1e-3 1e5]);
% ylim([0 1]);
grid on;
hold on;
title(['($\kappa_{e}=$', num2str(par.data(1,7)),')'], ... 
    'Interpreter','latex','FontSize',20);

subplot(2,1,2);
plot(kk0,imag_w(:,rootNo)/abs(wcs(1)),'b.-','markersize',15);
ylabel('\gamma/\omega_{ce}');
xlabel('k\rho_{ce}');
% grid on;
hold on;
% xlim([0,0.37]);
% ylim([-0.05,0.0]);

%% plot all perturbed and polarization quantities.
% pola(1,:)=dEy;
% pola(2,:)=dEy;
% pola(3,:)=dEz;
% pola(4,:)=dBx;
% pola(5,:)=dBy;
% pola(6,:)=dBz;
% pola(7,:)=dUE;
% pola(8,:)=dUB;
% pola(9,:)=dUE./(dUE+dUB); % UE/(UE+UB)
% pola(10,:)=dExs./dEs; % Ex^2/E^2
% pola(11,:)=dEys./dEs; % Ey^2/E^2
% pola(12,:)=dEzs./dEs; % Ez^2/E^2=E_parallel^2/E^2
% pola(13,:)=kdotdEs./kdEs; % |k dot E|^2/(k^2 * |E|^2)
% pola(14,:)=kdotdEs./(kdotdEs+kcrossdEs); % |k dot E|^2 / ( kdotE + |k cross E|^2 )
% pola(15,:)=dBxs./dBs; % Bx^2/B^2
% pola(16,:)=dBys./dBs; % By^2/B^2
% pola(17,:)=dBzs./dBs; % Bz^2/B^2=B_parallel^2/B^2
% pola(18,:)=epsilonB; % ellipticity
% pola(19,:)=thetaB; % angle of B major axis
% pola(20,:)=absalphaB; % |By/Bx|
% pola(21,:)=phiB; % angle(By/Bx)
% pola(22,:)=dJx;
% pola(23,:)=dJy;
% pola(24,:)=dJz;

% modules_path = '../../../../src';
% addpath(modules_path);
% 
% % h=figure('unit','normalized','Position',[0.01 0.45 0.5 0.6],'DefaultAxesFontSize',15);
% figure;
% for idx_NdEB=1:N_dEB
%     subplot(8,3,idx_NdEB)
%     for iRoot=1:1
%         plot(kk0,real(Pola_ik(idx_NdEB,:,iRoot)),'b.','markersize',5);
%         hold on;
%     end
%     ylabel(getStrOfPolarzation(idx_NdEB));
%     xlabel('kd_i');
%     grid on;
% end
% rmpath(modules_path); % Remove folders from search path

