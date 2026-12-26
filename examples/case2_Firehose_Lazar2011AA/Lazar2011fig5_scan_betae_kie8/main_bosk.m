% @Description: The model's main algorithm employs a hybrid distribution 
% function to integrate the subtracted-kappa, subtracted-Maxwellian, 
% and mixed distributions for a comprehensive plasma description.
% Ref.: 
% Lazar, M., and Poedts, S. and Schlickeiser, R. (2011), Proton firehose instability in bi-Kappa
% distributed plasmas, A&A, doi:10.1051/0004-6361/201116982.
% Astfalk, P., T. Görler, and F. Jenko (2015), DSHARK: A dispersion relation solver for obliquely 
% propagating waves in bi-kappa-distributed plasmas, 
% J. Geophys. Res. Space Physics, doi:10.1002/2015JA021507.
% @Filename: main_bosk.m
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
% @Date: 2023-08-1
% @LastEditors: Bai Wei
% @LastEditTime: 2026.07.26

close all;
clear;
clc;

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
B0 = 1.418927248801756e-04;  % background magnetic field in z direction 
nk = 180;
kk0 = linspace(1e-4,6.0,nk);

%
par = importdata('./bosk.in', ' ', 1); % read input parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPT - Propagation direction option.
% For a subtracted-kappa plasma, choose:
% Parallel propagation (k || B0)
theta = 0.0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%
EPS0 = 1.0e-1;

% Parallel propagation (k || B0)
modules_path = '../../../src/SK_parallel';
addpath(modules_path);
plasmaParams = getPlasmaParameters(B0,par,J_opt); 
if sum(plasmaParams.index_sm)==0
    solver = @(kx,kz,plasmaParams) solver_sk(kx,kz,plasmaParams,sp);
elseif sum(plasmaParams.index_sk)==0
    solver = @(kx,kz,plasmaParams) solver_sm(kx,kz,plasmaParams,sp);
else
    solver = @(kx,kz,plasmaParams) solver_mixed(kx,kz,sp);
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
di = sqrt(c2)/wps(2);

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

%%;
nTez = 200;
index_e = 1;
Tex_eV = 1.0e3;
%%
% Tezs_eV = logspace(log(Tex_eV*0.1),log(2*Tex_eV),nTez); % unit: eV
Tezs_eV = logspace(2.8,5.0,nTez); % unit: eV
tic;
for iTez = 1:nTez
    if(mod(iTez,nTez/5) == 0)
        fprintf('Progress: %2.1f%%\n',iTez/nTez*100);
    end
    Tez_eV = Tezs_eV(iTez);
    par.data(index_e,4) = Tez_eV;
    plasmaParams = getPlasmaParameters(B0,par,J_opt); 
    Tezs(iTez) = plasmaParams.Tsz(1); % Unit: K
    for ik = 1:nk
        k = kk0(ik)/di;
        kx = k*sin(theta); % perpendicular to the magnetic B0
        kz = k*cos(theta); % parallel to the magnetic B0
        [w,eigVec] = solver(kx,kz,plasmaParams);
        ww(ik,iTez,:) = w;
    end

end
runtime = toc;
display_runtime(runtime);
fprintf('=====\n');
% fprintf('\n=====\n');
rmpath(modules_path); % Remove folders from search path
kkz = kk0(ik);
TexOverTezs = plasmaParams.Tsx(1)./Tezs;

%%
betaezs = 2*mu0*kB.*ns0(1).*Tezs_eV./B0^2; % beta_para
%
% betasz = 2*mu0*kB.*ns0.*Tsz./B0^2; % beta_para
betasx = 2*mu0*kB.*ns0.*Tsx./B0^2; % beta_perp
vA = B0/sqrt(mu0*sum(ms.*ns0)); % Alfven speed
%
% disp(['betaz = ', num2str(betasz)]);
disp(['betax = ', num2str(betasx)]);
disp(['Alfven speed: vA/c = ', num2str(vA/sqrt(c2))]);

%% Save data
% Create a new data folder if it doesn't exist
currentPath = pwd;
foldername = 'output';
run('../../../tools/createDateFile(currentPath,foldername)');
fname = ['./',foldername,'/boskData.mat'];
save(fname,'par','kk0','TexOverTezs','ww','wps','wcs','runtime');

%% Load data
foldername = 'output';
fname = ['./',foldername,'/boskData.mat'];
load(fname);
real_w = real(ww);
imag_w = imag(ww);

% for ik=1:length(kk0)
%     Pola_ik(1:N_dEB,ik,:) = Pola(1:N_dEB,ik,1,:);
% end

%% plot all roots
% h=figure('unit','normalized','Position',[0.01 0.45 0.5 0.6],'DefaultAxesFontSize',15);
% subplot(2,1,1);
% plot(kk0,real_w(:,:)/abs(wcs(2)),'k.');
% ylabel('\omega_r/\Omega_{i}');
% xlabel('kd_i');
% grid on;
% % ylim([0,0.5]);
% 
% subplot(2,1,2);
% plot(kk0,imag_w(:,:)/abs(wcs(2)),'k.','markersize',10);
% ylabel('\gamma/\Omega_{i}');
% xlabel('kd_i');
% grid on;
% % xlim([0,0.37]);
% ylim([-0.05,0.4]);

%% plot the selected roots
% rootNo = 1:30;
% h=figure('unit','normalized','Position',[0.01 0.45 0.5 0.6],'DefaultAxesFontSize',15);
% subplot(2,1,1);
% plot(kk0,real_w(:,rootNo)/abs(wcs(2)),'k.','markersize',15);
% ylabel('\omega_r/\Omega_{i}');
% xlabel('kd_i');
% % xlim([1e-3 1e5]);
% ylim([0 0.5]);
% grid on;
% hold on;
% title(['($\kappa_{e}=$', num2str(par.data(1,7)),')'], ... 
%     'Interpreter','latex','FontSize',20);
% 
% subplot(2,1,2);
% plot(kk0,imag_w(:,rootNo)/abs(wcs(2)),'b.-','markersize',15);
% ylabel('\gamma/\Omega_{i}');
% xlabel('kd_i');
% % grid on;
% hold on;
% % xlim([0,0.4]);
% ylim([-0.05,0.4]);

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


%% Growth rate and frequency contour plot
[KK0,TexTezs] = meshgrid(kk0,log10(TexOverTezs));
% [KK0,TexTezs] = meshgrid(kk0,(TexOverTezs));

ww_contour = ww/abs(wcs(2));
% index = imag(ww_contour) < 2.0e-2; %8e-6;
index = (imag(ww_contour) < 2.0e-2) & (imag(ww_contour) > 0.0); %8e-6;
ww_contour(index) = NaN + 1i*NaN;
realw_contour = real(ww_contour);
imagw_contour = imag(ww_contour);
num_contour = 1;

h=figure('unit','normalized','Position',[0.01 0.2 0.4 0.5],'DefaultAxesFontSize',20);
for ii=1:num_contour
    contourf(KK0,TexTezs,realw_contour(:,:,ii)',30);
    hold on;
end
grid on;
shading interp
colormap('jet');
colorbar;
xlabel('kd_i');
ylabel('$\log_{10}(T_{\perp e}/T_{\parallel e})$','Interpreter','latex');
title(['$\omega_r/\omega_{ci}:',...
       '\kappa_{e}=$',num2str(par.data(1,7)), ...
      '$, \kappa_{i}=$',num2str(par.data(1,7))],...
      'Interpreter','latex');
% xlim([1e-3 1e5]);
% ylim([0 1e1]);

%
h=figure('unit','normalized','Position',[0.01 0.2 0.4 0.5],'DefaultAxesFontSize',20);
for ii=1:num_contour
    % contourf(KK0,TexTezs,log10(imagw_contour(:,:,ii))',30);
    contourf(KK0,TexTezs,imagw_contour(:,:,ii)',30);
    hold on;
end
yline(log10(0.5),'--y','LineWidth',2)

grid on;
shading interp
colormap('jet');
colorbar;
xlabel('kd_i');
ylabel('$\log_{10}(T_{\perp e}/T_{\parallel e})$','Interpreter','latex');
title(['$\gamma/\omega_{ci}:',...
       '\kappa_{e}=$',num2str(par.data(1,7)), ...
      '$, \kappa_{i}=$',num2str(par.data(2,7))],...
      'Interpreter','latex');
% xlim([1e-3 1e5]);
% ylim([0 1e1]);

%%  
gamma = imagw_contour(:,:,1);
gamma(gamma < 2e-2)=NaN;
TexTe_max = nan(size(kk0));
gamma_max = nan(size(kk0));

for i=1:length(kk0)

    [gmax,ind]=max(gamma(i,:));

    if ~isnan(gmax)
        gamma_max(i)=gmax;
        TexTe_max(i)=log10(TexOverTezs(ind));
    end

end

%%
surface([kk0;kk0],...
        [TexTe_max;TexTe_max],...
        zeros(2,length(kk0)),...
        [gamma_max;gamma_max],...
        'facecol','no',...
        'edgecol','interp',...
        'linewidth',4)

colorbar
colormap('jet')

%%
yyaxis left

plot(kk0,TexTe_max,...
    'k','LineWidth',3)

ylabel('$\log_{10}(T_{\perp e}/T_{\parallel e})$',...
       'Interpreter','latex')


yyaxis right

plot(kk0,gamma_max,...
    'r--','LineWidth',2)

ylabel('$\gamma_{max}/\omega_{ci}$',...
       'Interpreter','latex')

xlabel('$kd_i$','Interpreter','latex')

grid on


