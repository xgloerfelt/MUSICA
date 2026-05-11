% --------------------------------------------------------
% --------------------------------------------------------
% Script MatLab pour la relecture des champs moyens
% --------------------------------------------------------
% couches limites turbulentes hypersoniques
% --------------------------------------------------------
% --------------------------------------------------------
close all; clear all;
warning off;
nfig=1;
iprint=0;
rep_scan='/home/xavier/SCAN_TBL/';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Re_x_t3a = [1.520E+04,3.240E+04,6.700E+04,1.006E+05,1.348E+05,1.692E+05,2.035E+05,2.384E+05,...
        2.735E+05,3.093E+05,3.447E+05,3.822E+05,4.189E+05,4.548E+05,4.908E+05,5.273E+05];
Re_th_t3a = [79.7,117.4,176.5,224.9,272.3,322.8,384.5,456.3,538.9,627.5,710.5,796.5,897.0,...
        980.2,1054.6,1136.6];
Cf_t3a = [0.005203,0.003723,0.002645,0.002272,0.002098,0.002209,0.002703,0.003801,0.004849,...
      0.004861,0.004722,0.004553,0.004418,0.004292,0.004207,0.004079];
H_t3a = [2.621,2.562,2.484,2.390,2.281,2.120,1.896,1.677,1.567,1.509,1.489,1.477,1.466,...
        1.461,1.455,1.456]; % Shape factor
d_99_t3a = [1.84,2.71,4.17,5.68,6.86,8.11,10.47,12.89,15.27,17.65,19.66,21.71,24.14,26.20,...
        27.58,29.50];
Tu_t3a = [3.043,2.793,2.434,2.197,2.001,1.882,1.760,1.647,1.538,1.451,1.361,1.295,1.227,...
          1.206,1.141,1.101];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

rep='./';
%rep='test_SA/';

% Gas properties
% --------------
gam=1.4;
rg=287.06;
Pr=0.723;

% Sutherland's law
% ----------------
mu_0=1.716e-5;
T_0=273.15;
S_0=110.4;

% Flow conditions
% ---------------
read_info
isolver=2;

% Reference lengthscale
% =====================    
Lref=L_ref;
L=Lref;

% Read grid
% =========
read_grid3
for n=1:nbloc
    bl(n).X=bl(n).X*L_scale;
    bl(n).Y=bl(n).Y*L_scale;
    bl(n).Z=bl(n).Z*L_scale;
end
nx=bl(1).nx;
ny=bl(1).ny;
nz=bl(1).nz;
if isolver==1
    X=bl(1).X;
    Y=bl(1).Y;
elseif isolver==2
    X=bl(1).X(:,1);
    Y=bl(1).Y(1,:);
end
Z=bl(1).Z;

% Read averaged fields
% ====================
read_stats

% visualisation champs moyens
% ===========================
%vizu_moyen

% Compute integral quantities
% =================================================
disp('-> compute integral quantities ..')
iplot_delta=1;
calc_delta

%return

% Calcul de utau
% ==============
disp('-> calcul utau ..')
calc_utau

% Inlet Reynolds number
% ---------------------
Re_inlet=50.;
X_start=Re_inlet^2*mu_ref/(rho_ref*U_ref);
%X_start=0;
X=X+X_start;

% Reynolds number based on x
% --------------------------
Rem_ref=rho_ref*U_ref/mu_ref;
Rex=X*Rem_ref;

%%%%%%%%%%%%%%%%%%
%ouv_fig(nfig,7,4);
figure
nfig=nfig+1;
plot(Rex,Cf,'b','linewidth',2)
hold on
plot(Rex,Cf2,'r','linewidth',2)
plot(Re_x_t3a,Cf_t3a,'ko','markerfacecolor','k')

%set(gca,'XLim',[0. 96])
set(gca,'YLim',[0 6]*1e-3)
xlabel('$x/\delta_0$','FontSize',12,'interpreter','latex')
ylabel('$C_f$','FontSize',12,'interpreter','latex')
set(gca,'FontSize',12);
 

%%%%%%%%%%%%%%%%%%
ouv_fig(nfig,7,4);
nfig=nfig+1;
plot(Rtheta(10:nx-10),Cf(10:nx-10),'b','linewidth',2)
hold on

%set(gca,'XLim',[1000 2900])
xlabel('$x/\delta_{ref}$','FontSize',12,'interpreter','latex')
ylabel('$C_f$','FontSize',12,'interpreter','latex')
set(gca,'FontSize',12);
 
return

% Resolution in wall units
% ========================
iresol=1;
if iresol==1,trace_resol;end
%return

% Streamwise velocity profiles
% ============================
trace_profu

%return

trace_profrms

return
