% plot subtracted-kappa distributions
% baiweiphys@gmail.com

clear;
close all;
clc;

%
% pltc=[0.0  1.0  0.0 % different colors
%   1.0  0.0  0.0
%   1.0  0.6  0.0
%   0.8  0.8  0.0
%   0.2  0.2  1.0
%   0.9  0.0  0.9
%   0.0  0.8  0.8
%   0.0  0.0  0.0
%   0.6  0.0  0.0
%   0.4  0.7  0.4 
%   0.0  0.0  0.5 
%   0.6  0.0  0.6 
%   0.0  0.5  1.0
%   ];

% With RGB values
pltc = [
  1.0  0.0  0.0   % RGB(255,0,0) - Red
  0.0  1.0  0.0   % RGB(0,255,0) - Green
  1.0  0.6  0.0   % RGB(255,153,0) - Orange
  0.2  0.8  1.0   % RGB(51,204,255) - Sky Blue
  0.2  0.2  1.0   % RGB(51,51,255) - Deep Blue
  0.9  0.0  0.9   % RGB(229,0,229) - Magenta
  0.0  0.8  0.8   % RGB(0,204,204) - Cyan
  0.0  0.0  0.0   % RGB(0,0,0) - Black
  0.6  0.0  0.0   % RGB(153,0,0) - Dark Red
  0.4  0.7  0.4   % RGB(102,178,102) - Light Green
  0.0  0.0  0.5   % RGB(0,0,128) - Navy Blue
  0.6  0.0  0.6   % RGB(153,0,153) - Purple
  0.0  0.5  1.0   % RGB(0,128,255) - Bright Blue
];



% Default SI unit
c2 = (2.99792458e8)^2; % speed of ligth c^2
epsilon0 = 8.854187817E-12;
mu0 = 1/(c2*epsilon0);
kB = 1.38064852e-23;
qe = 1.60217662e-19; % electron charge, coulombs
mp = 1.6726219e-27; % proton mass, kg
me = 9.1094e-31; % electron mass, kg


% set parameters
us0 = 0; % drift velocity
Tzs_ev = 1.0e2;
Txs_ev = 1.0e2;
Tzs = Tzs_ev*qe/kB; % eV -> K
Txs = Txs_ev*qe/kB; % eV -> K

kappa_threshold = 501;
% input variables
% kappas = [2,   2,   2,   2,   301, 301, 301, 301];
% betas =  [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5];
% deltas = [0.1, 0.2, 0.3, 0.4, 0.1, 0.2, 0.3, 0.4];
%
kappas = [2,   4,   8,   16,  500,  600];
betas =  [0.5, 0.5, 0.5, 0.5, 0.5, 0.5];
deltas = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
%
% kappas = [2,    2,    2,    2];
% betas =  [10.0, 10.0, 10.0, 10.0];
% deltas = [1.0,  0.9,  0.8,  0.6];

%
%linestyle = ["-^k","-sk","-ok","-k","--k"];
% linestyle = ["c","g","b","m","r"];
%
vxs = linspace(1.0e-6,6.0,1e3);
vzs = linspace(-6.0,6.0,1e3);
[VZ,VX] = meshgrid(vzs,vxs);

% kappas
legend_txt1 = strings(1, length(kappas));
for idx_kappa = 1:length(kappas)
    if (kappas(idx_kappa )>kappa_threshold)
        legend_txt1(idx_kappa) = "$\kappa\rightarrow\infty$";
    else
        legend_txt1(idx_kappa) = sprintf("$\\kappa=%d$", kappas(idx_kappa));
    end
end

% betas
legend_txt2 = strings(1, length(betas));
for idx_beta = 1:length(betas)
    legend_txt2(idx_beta) = sprintf("$\\beta=%.1f$", betas(idx_beta));
end

% deltas
legend_txt3 = strings(1, length(deltas));
for idx_delta = 1:length(deltas)
    legend_txt3(idx_delta) = sprintf("$\\Delta=%.1f$", deltas(idx_delta));
end


f0z = zeros(length(kappas), length(vzs));
f0x = zeros(length(kappas), length(vxs));

for kk = 1:length(kappas)
    kappa = kappas(kk);
    beta = betas(kk);
    delta  = deltas(kk);
    for ii = 1:length(vzs)
        if kappa > kappa_threshold
            % parallel SM distribution
            vtz = sqrt(2.0*kB.*Tzs./me); % SM plasma
            VDFz =@(vz) VDFz_sm(vz,us0/vtz); % SM plasma
            % perpendicular SM distribution
            VDFx = @(vx) VDFx_sm(vx,beta,delta); % SM plasma
        else
            % parallel SK distribution
            vtz = sqrt((2.0-3.0/kappa).*kB.*Tzs./me); % SK plasma
            VDFz = @(vz) VDFz_sk(vz,kappa,us0/vtz);   % SK plasma
            % perpendicular SK distribution
            VDFx = @(vx) VDFx_sk(vx,kappa,beta,delta);  % SK plasma
        end
        vz = vzs(ii);
        f0z(kk,ii) = VDFz(vz);
        %
        vx = vxs(ii);
        f0x(kk,ii) = VDFx(vx);
    end
end


%% Plots
h=figure('unit','normalized','Position',[0.01 0.4 0.7 0.5],'DefaultAxesFontSize',23);
ha = tight_subplot(1,3,[0.01 0.05],[0.17 0.1],[0.08 0.02]);

%%
axes(ha(1)); 
for ii=1:length(kappas)
    if (kappas(ii)>kappa_threshold)
        semilogy(vzs,f0z(ii,:),'k--','LineWidth',4);
    else
        semilogy(vzs,f0z(ii,:),'-','Color',pltc(ii,:),'LineWidth',4);
    end
    hold on
end
% axis equal;
legend(legend_txt1,'Location','best','Interpreter','latex','FontSize',28);
legend("boxoff");
ylim([1e-9,1.0e0]);
xlabel("$v_{\parallel}/\theta_{\parallel}$",'Interpreter','latex','FontSize',32);
ylabel("Normalized Distributions");
% ylabel("$F_{0\parallel}^{\mathrm{SK}}$",'Interpreter','latex','FontSize',30);
title(["(a) $F_{0\parallel}^{\mathrm{SK}}$"],'Interpreter','latex','FontSize',28)
set_XY_Tick;

%%
axes(ha(2)); 
for ii=1:length(kappas)
    if (kappas(ii)>kappa_threshold)
        semilogy(vxs,f0x(ii,:),'k--','LineWidth',4);
    else
        semilogy(vxs,f0x(ii,:),'-','Color',pltc(ii,:),'LineWidth',4);
    hold on;
    end
end
axes(ha(2));
legend(legend_txt1,'Location','best','Interpreter','latex','FontSize',28);
legend("boxoff");
xlim([0,5]);
% ylim([1e-4,3e-1]);
ylim([1e-9,1.0e0]);
xlabel("$v_{\perp}/\theta_{\perp}$",'Interpreter','latex','FontSize',32);
% ylabel("$F_{0\perp}^{\mathrm{SK}}$",'Interpreter','latex','FontSize',30);
title("(b) $F_{0\perp}^{\mathrm{SK}}$ ($\beta=0.5, \Delta=1$)",'Interpreter','latex','FontSize',28)
% set(ha(2),'YTickLabel','');
set_XY_Tick;

%%
kappas = [2,   2,   2,   2,   2,   2];
betas =  [0.5, 0.5, 0.5, 0.5, 0.5, 0.5];
deltas = [1.0, 0.9, 0.8, 0.7, 0.5, 0.2];
%
% deltas
legend_txt3 = strings(1, length(deltas));
for idx_delta = 1:length(deltas)
    legend_txt3(idx_delta) = sprintf("$\\Delta=%.1f$", deltas(idx_delta));
end
%
f0z = zeros(length(kappas), length(vzs));
f0x = zeros(length(kappas), length(vxs));

for kk = 1:length(kappas)
    kappa = kappas(kk);
    beta = betas(kk);
    delta  = deltas(kk);
    for ii = 1:length(vzs)
        if kappa > kappa_threshold
            % parallel SM distribution
            vtz = sqrt(2.0*kB.*Tzs./me); % SM plasma
            VDFz =@(vz) VDFz_sm(vz,us0/vtz); % SM plasma
            % perpendicular SM distribution
            VDFx = @(vx) VDFx_sm(vx,beta,delta); % SM plasma
        else
            % parallel SK distribution
            vtz = sqrt((2.0-3.0/kappa).*kB.*Tzs./me); % SK plasma
            VDFz = @(vz) VDFz_sk(vz,kappa,us0/vtz);   % SK plasma
            % perpendicular SK distribution
            VDFx = @(vx) VDFx_sk(vx,kappa,beta,delta);  % SK plasma
        end
        vz = vzs(ii);
        f0z(kk,ii) = VDFz(vz);
        %
        vx = vxs(ii);
        f0x(kk,ii) = VDFx(vx);
    end
end

%%
axes(ha(3)); 
for ii=1:length(kappas)
    if (kappas(ii)>kappa_threshold)
        semilogy(vxs,f0x(ii,:),'k--','LineWidth',4);
    else
        semilogy(vxs,f0x(ii,:),'-','Color',pltc(ii,:),'LineWidth',4);
    hold on;
    end
end
axes(ha(3));
legend(legend_txt3,'Location','best','Interpreter','latex','FontSize',28);
legend("boxoff");
xlim([0,5]);
% ylim([1e-4,3e-1]);
ylim([4e-4,5.0e-1]);
xlabel("$v_{\perp}/\theta_{\perp}$",'Interpreter','latex','FontSize',32);
% ylabel("$F_{0\perp}^{\mathrm{SK}}$",'Interpreter','latex','FontSize',30);
title("(c) $F_{0\perp}^{\mathrm{SK}}$ ($\kappa=2,\beta=0.5$)",'Interpreter','latex','FontSize',28)
% set(ha(3),'YTickLabel','');
set_XY_Tick;

%% 
% set(gcf,'Units','inches');
% screenposition = get(gcf,'Position');
% set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
%   'PaperSize',[screenposition(3:4)]);

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

filename = "VDF1D_sk";

print(filename,'-dpdf','-bestfit');
