function pola = polarization_para(w,eigVec,kx,kz,index_sk,index_sm,kappas,J_opt)
% Calculate the polarization quantities for Parallel Propagation
% Ref. Xie et al., BO2.0: Plasma wave ans instability analysis with enhanced polarization calcuations (2021).
% @Filename: calculate_Polarization.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2023-8-16
% @LastEditors: Bai Wei
% @LastEditTime: 2026-06-14

J = floor(J_opt);  % Use the floor function to get the integer part

params_with_unit;
%
% S_sk = sum(index_sk);
kappas_sk = kappas(index_sk);
%
S_sm = sum(index_sm);
%
Num_dEB = 24;  % Total number of complex perturbed and polarization quantities.
pola = zeros(Num_dEB,size(w,2));

if sum(index_sm)==0
    % only subtracted-kappa (SK)
    ind_Jx_sk = getIndexOfBlkMatrix_sk(kappas_sk,1);
    ind_Jy_sk = getIndexOfBlkMatrix_sk(kappas_sk,2);
    ind_Jz_sk = getIndexOfBlkMatrix_sk(kappas_sk,3);
    dJx = eigVec(ind_Jx_sk(end),:);
    dJy = eigVec(ind_Jy_sk(end),:);
    dJz = eigVec(ind_Jz_sk(end),:);
elseif sum(index_sk)==0
    % only subtracted-Maxwellian (SM)
    dJx1_sm = eigVec(end-7,:);
    dJy1_sm = eigVec(end-6,:);
    ind_Jx2_sm = getIndexOfBlkMatrix_sm(S_sm,J,1);
    ind_Jy2_sm = getIndexOfBlkMatrix_sm(S_sm,J,2);
    ind_Jz_sm = getIndexOfBlkMatrix_sm(S_sm,J,3);
    dJx2_sm = eigVec(ind_Jx2_sm(end),:);
    dJy2_sm = eigVec(ind_Jy2_sm(end),:);
    dJz_sm = eigVec(ind_Jz_sm(end),:);
    %
    dJx = dJx1_sm + dJx2_sm;
    dJy = dJy1_sm + dJy2_sm;
    dJz = dJz_sm;
else
    % mixed of SK and SM
    ind_Jx_sk = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,1);
    ind_Jy_sk = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,2);
    ind_Jz_sk = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,3);
    %
    ind_Jx2_sm = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,4);
    ind_Jy2_sm = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,5);
    ind_Jz_sm = getIndexOfBlkMatrix_mixed(S_sm,kappas_sk,J,6);
    %
    dJx_sk = eigVec(ind_Jx_sk(end),:);
    dJy_sk = eigVec(ind_Jy_sk(end),:);
    dJz_sk = eigVec(ind_Jz_sk(end),:);
    %
    dJx1_sm = eigVec(end-7,:);
    dJy1_sm = eigVec(end-6,:);
    dJx2_sm = eigVec(ind_Jx2_sm(end),:);
    dJy2_sm = eigVec(ind_Jy2_sm(end),:);
    dJz_sm = eigVec(ind_Jz_sm(end),:);
    %
    dJx = dJx1_sm + dJx2_sm + dJx_sk;
    dJy = dJy1_sm + dJy2_sm + dJy_sk;
    dJz = dJz_sm + dJz_sk;
end

%
% dEB = eigVec((size(w,1)-5):end,idxRoot); % polarization data (dE,dB)
dEB = eigVec(end-5:end,:);
wd = w; % wd=omega solved from eigen matrix

% normalization of polarizations
% if(abs(dEB(1))<0.1*sqrt(abs(dEB(1))^2+abs(dEB(2))^2+abs(dEB(3))^2))
%     tmp=dEB(3); % if dEx is small, normalize by dEz, to test
% else
%     tmp=dEB(1);
% end

tmp=dEB(1,:);

% dV = eigenVector(:,indexRoot)./tmp;
dEB = dEB./tmp;

ctmp=sqrt(real(dEB(1,:)).^2+real(dEB(2,:)).^2+real(dEB(3,:)).^2+...
          imag(dEB(1,:)).^2+imag(dEB(2,:)).^2+imag(dEB(3,:)).^2);
dEB=dEB./ctmp; % normalized (E,B) 
      
dEx=dEB(1,:); % Ex
dEy=dEB(2,:); % Ey
dEz=dEB(3,:); % Ez
dBx=dEB(4,:); % Bx
dBy=dEB(5,:); % By
dBz=dEB(6,:); % Bz

dEx2=dEx.*conj(dEx); % Ex^2, here 's' means square
dEy2=dEy.*conj(dEy); % Ey^2
dEz2=dEz.*conj(dEz); % Ez^2
dE2=dEx2+dEy2+dEz2; % E^2
dUE=0.5*dE2*epsilon0; % electric energy; Note: extra factor 0.5 for time average
dBx2=dBx.*conj(dBx); % Bx^2
dBy2=dBy.*conj(dBy); % By^2
dBz2=dBz.*conj(dBz); % Bz^2
dB2=dBx2+dBy2+dBz2; % B^2
dUB=0.5*dB2/mu0; % magnetic energy; Note: extra factor 0.5 for time average

pola(1:6,:)=dEB(1:6,:); % store dEB

pola(7,:)=dUE;
pola(8,:)=dUB;
pola(9,:)=dUE./(dUE+dUB); % UE/(UE+UB)
pola(10,:)=dEx2./dE2; % Ex^2/E^2
pola(11,:)=dEy2./dE2; % Ey^2/E^2
pola(12,:)=dEz2./dE2; % Ez^2/E^2=E_parallel^2/E^2

% kdotE2 = kx^2*dExs + kz^2*dEzs; % |k dot E|^2 from Denton, wrong?
kdotdE2=(kx*dEx+kz*dEz).*conj(kx*dEx+kz*dEz); % |k dot E|^2
% kcrossdE2=abs(sqrt((-kz*dEy)^2+(kz*dEx-kx*dEz)^2+(kx*dEy)^2)); % to check
kcrossdE2=abs((-kz*dEy).^2)+abs((kz*dEx-kx*dEz).^2)+abs((kx*dEy).^2);
kdE2=(kx^2+kz^2).*dE2; % k^2 * |E|^2
pola(13,:)=kdotdE2./kdE2; % |k dot E|^2/(k^2 * |E|^2)
pola(14,:)=kdotdE2./(kdotdE2+kcrossdE2); % |k dot E|^2 / ( kdotE + |k cross E|^2 )
pola(15,:)=dBx2./dB2; % Bx^2/B^2
pola(16,:)=dBy2./dB2; % By^2/B^2
pola(17,:)=dBz2./dB2; % Bz^2/B^2=B_parallel^2/B^2

% ellipticity and angle of B major axis
alphaB=dBy./dBx; % By/Bx
epsilonB=(abs(1-1i*alphaB)-abs(1+1i*alphaB))./(abs(1-1i*alphaB)+...
          abs(1+1i*alphaB)+1e-100);
absalphaB=abs(alphaB);
phiB=angle(alphaB);
thetaA=0.5*acot(-(cos(2*phiB)+1./absalphaB.^2)./(sin(2*phiB)));
%
ID = cos(2*thetaA)+absalphaB.^2.*cos(2*(phiB+thetaA))<0;
thetaA(ID)=thetaA(ID) + pi/2;
%
thetaB=atan((absalphaB.*cos(thetaA+phiB))./cos(thetaA));
        
pola(18,:)=epsilonB; % ellipticity
pola(19,:)=thetaB; % angle of B major axis
pola(20,:)=absalphaB; % |By/Bx|
pola(21,:)=phiB; % angle(By/Bx)

% Pola(indexth,indexk,npolaf-3)=kx; % kx without normalized
% Pola(indexth,indexk,npolaf-2)=kz; % kz without normalized
% Pola(indexth,indexk,npolaf-1)=sqrt(kx^2+kz^2); % k without normalized
% Pola(indexth,indexk,npolaf)=wd; % frequency without normalized

pola(22,:)=dJx;
pola(23,:)=dJy;
pola(24,:)=dJz;
%%
        % 
        % 
        % 
        % dJsx=zeros(1,S); dJsy=0.*dJsx; dJsz=0.*dJsx;
        % if(iem==1 || iem==2) % kinetic EM version
        %   % 20-11-15 00:32 new feature to calculate dJs_xyz of each species
        %   for s=1:S
        %     indjs=[ids0(s):1:ids1(s),ids2(s)]; % index [v_snj, js] for species #s
        %     dJsx(s)=-sum(dV(0*SNJ1+indjs))*(1i*epsilon0);
        %     dJsy(s)=-sum(dV(1*SNJ1+indjs))*(1i*epsilon0);
        %     dJsz(s)=-sum(dV(2*SNJ1+indjs))*(1i*epsilon0);
        %   end
        %   dJx=sum(dJsx); dJy=sum(dJsy); dJz=sum(dJsz);
        % 
        %   % calculate density & velocity polarization of each species from
        %   % dJs_xyz, where the belove equations are from the comparison with
        %   % fluid model, i.e., dJs=qs*(dns*vds0+ns0*dvs)
        %   tmps=(kx*dJsx+kz*dJsz)./wd;
        %   dns=tmps./qs;
        % 
        %   withdn=1; % 2020-12-16 12:27
        %   dvsx=(dJsx-withdn*tmps.*vdsx)./(qs.*ns0);
        %   dvsy=(dJsy-withdn*tmps.*vdsy)./(qs.*ns0);
        %   dvsz=(dJsz-withdn*tmps.*vdsz)./(qs.*ns0);
        % elseif(iem==3) % multi-fluid EM version, 20-12-24 20:29
        %   for s=1:S
        %     dns(s)=dV(4*(s-1)+1);
        %     dvsx(s)=dV(4*(s-1)+2);
        %     dvsy(s)=dV(4*(s-1)+3);
        %     dvsz(s)=dV(4*(s-1)+4);
        %   end
        %   dJsx=qs.*(dns.*vdsx+ns0.*dvsx);
        %   dJsy=qs.*(dns.*vdsy+ns0.*dvsy);
        %   dJsz=qs.*(dns.*vdsz+ns0.*dvsz);
        %   dJx=sum(dJsx); dJy=sum(dJsy); dJz=sum(dJsz);
        % end
        % 
        % % store dJ_xyz (3), dJ_sxyz (3*S), dn_s (S), dv_sxyz (3*S)
        % Pola(jpa,jpb,jpl,npolaf+1)=dJx;
        % Pola(jpa,jpb,jpl,npolaf+2)=dJy;
        % Pola(jpa,jpb,jpl,npolaf+3)=dJz;
        % for s=1:S
        %   idps=npolaf+3+npolas*(s-1);
        %   Pola(jpa,jpb,jpl,idps+1)=dJsx(s);
        %   Pola(jpa,jpb,jpl,idps+2)=dJsy(s);
        %   Pola(jpa,jpb,jpl,idps+3)=dJsz(s);
        %   Pola(jpa,jpb,jpl,idps+4)=dns(s);
        %   Pola(jpa,jpb,jpl,idps+5)=dvsx(s);
        %   Pola(jpa,jpb,jpl,idps+6)=dvsy(s);
        %   Pola(jpa,jpb,jpl,idps+7)=dvsz(s);
        % end

end