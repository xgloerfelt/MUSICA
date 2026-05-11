clear all, close all
nfig=1;
iprint=0;

rep='./';
%rep='test_SA/';

% # of record
% ===========
nr=4;

% flow conditions
% ===============
read_info
isolver=2;
gam=1.4;
rg=287.06;

% read grid
% =========
is_curv3=0;
% read grid
read_grid3

for n=1:nbloc
    bl(n).X=bl(n).X*L_scale;
    bl(n).Y=bl(n).Y*L_scale;
    bl(n).Z=bl(n).Z*L_scale;
end
nx=bl(n).nx;
ny=bl(n).ny;
nz=bl(n).nz;
X=bl(n).X(:,1);
Y=bl(n).Y(1,:);
Z=bl(n).Z;

% read check planes
% =================
repp=rep;
read_plane_tbl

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

% similarity variable
% -------------------
for i=1:nx
    for j=1:ny
        etax(i,j)=Y(j)*sqrt(Rex(i))/X(i); 
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Similarity solution
% ===================
%rep='./';
[header,resu]= hdrload([rep 'sim_sol.dat']);
sim_sol=resu;
eta   =sim_sol(:,1);
etai  =sim_sol(:,2); % <- eta_incomp (direct integ.)
u_bl  =sim_sol(:,3);
v_bl  =sim_sol(:,4);
feta  =sim_sol(:,5);
T_bl  =sim_sol(:,6);
rho_bl=sim_sol(:,7);
mu_bl =sim_sol(:,8);
neta=length(eta);

% Reconstruct V component on the grid
for i=1:nx
    xi=rho_ref*U_ref*X(i)*mu_ref;
    % interpolate data    
    RR=interp1(etai,rho_bl,Y(1:ny)*sqrt(Rem_ref/X(i)),'LINEAR','extrap');
    Ri(i,:)=RR;
    PP=interp1(etai,feta,Y(1:ny)*sqrt(Rem_ref/X(i)),'LINEAR','extrap');
    Psii(i,:)=sqrt(2*xi)*PP;
end

Vi=zeros(nx,ny);
for j=1:ny    
    i=1;
    Vi(i,j)=-(Psii(i+1,j)-Psii(i,j))/(X(i+1)-X(i));
    Vi(i,j)=Vi(i,j)/rho_ref/Ri(i,j);
    for i=2:nx-1
        Vi(i,j)=-(Psii(i+1,j)-Psii(i-1,j))/(X(i+1)-X(i-1));
        Vi(i,j)=Vi(i,j)/rho_ref/Ri(i,j);
    end
    i=nx;
    Vi(i,j)=-(Psii(i,j)-Psii(i-1,j))/(X(i)-X(i-1));
    Vi(i,j)=Vi(i,j)/rho_ref/Ri(i,j);
end

% $$$ %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% $$$ % Compare with similarity solution
% $$$ % ================================
% $$$ %repa='base_air/';
% $$$ figure
% $$$ plot(u_bl,etai,'k','linewidth',2)
% $$$ hold on
% $$$ 
% $$$ plot(r(nr).u(1,:)/U_ref,etax(1,:),'k')
% $$$ plot(r(nr).u(5,:)/U_ref,etax(5,:),'r')
% $$$ plot(r(nr).u(10,:)/U_ref,etax(10,:),'b')
% $$$ plot(r(nr).u(15,:)/U_ref,etax(15,:),'g')
% $$$ plot(r(nr).u(20,:)/U_ref,etax(20,:),'m')
% $$$ plot(r(nr).u(25,:)/U_ref,etax(25,:),'k--')
% $$$ plot(r(nr).u(30,:)/U_ref,etax(30,:),'r--')
% $$$ plot(r(nr).u(100,:)/U_ref,etax(100,:),'b--')
% $$$ plot(r(nr).u(150,:)/U_ref,etax(150,:),'g--')
% $$$ plot(r(nr).u(200,:)/U_ref,etax(200,:),'m--')
% $$$ plot(r(nr).u(250,:)/U_ref,etax(250,:),'c--')
% $$$ plot(r(nr).u(300,:)/U_ref,etax(300,:),'k-.')
% $$$ set(gca,'YLim',[0 10])
% $$$ xlabel('$u/U_e$','interpreter','latex','fontsize',14)
% $$$ ylabel('$\eta$','interpreter','latex','fontsize',14)
% $$$ 
% $$$ figure
% $$$ plot(sqrt(Rex(5))*Vi(5,:)/U_ref,etax(5,:),'k','linewidth',2)
% $$$ hold on
% $$$ plot(sqrt(Rex(1))*r(nr).v(1,:)/U_ref,etax(1,:),'k')
% $$$ plot(sqrt(Rex(5))*r(nr).v(5,:)/U_ref,etax(5,:),'r')
% $$$ plot(sqrt(Rex(10))*r(nr).v(10,:)/U_ref,etax(10,:),'b')
% $$$ plot(sqrt(Rex(15))*r(nr).v(15,:)/U_ref,etax(15,:),'g')
% $$$ plot(sqrt(Rex(20))*r(nr).v(20,:)/U_ref,etax(20,:),'m')
% $$$ plot(sqrt(Rex(25))*r(nr).v(25,:)/U_ref,etax(25,:),'k--')
% $$$ plot(sqrt(Rex(30))*r(nr).v(30,:)/U_ref,etax(30,:),'r--')
% $$$ plot(sqrt(Rex(100))*r(nr).v(100,:)/U_ref,etax(100,:),'b--')
% $$$ plot(sqrt(Rex(150))*r(nr).v(150,:)/U_ref,etax(150,:),'g--')
% $$$ plot(sqrt(Rex(200))*r(nr).v(200,:)/U_ref,etax(200,:),'m--')
% $$$ plot(sqrt(Rex(250))*r(nr).v(250,:)/U_ref,etax(250,:),'c--')
% $$$ plot(sqrt(Rex(300))*r(nr).v(300,:)/U_ref,etax(300,:),'k-.')
% $$$ set(gca,'YLim',[0 10])
% $$$ xlabel('$ v\sqrt{Re_x}/U_e$','interpreter','latex','fontsize',14)
% $$$ ylabel('$\eta$','interpreter','latex','fontsize',14)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
cmin=0;
cmax=1.2*U_ref;

figure
nfig=nfig+1;
colormap(jet)
pcolor(X,Y,r(nr).u'); 
shading interp
caxis([cmin cmax]);    
%axis image
%set(gca,'XLim',[-10 5])
set(gca,'YLim',[0 0.001])
xlabel('$x/\delta_0$','interpreter','latex','fontsize',14)
ylabel('$y/\delta_0$','interpreter','latex','fontsize',14)

if iprint==1,print -dpng uxy_T3A.png;end

figure
plot(X,r(4).p(:,100),'k')


figure
plot(r(1).p(100,:)-p_ref,Y,'k')
hold on
plot(r(2).p(100,:)-p_ref,Y,'r')
plot(r(3).p(100,:)-p_ref,Y,'b')
plot(r(4).p(100,:)-p_ref,Y,'g')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù

figure
nfig=nfig+1;
colormap(jet)
pcolor(X,Y,r(nr).v'); 
hold on
shading interp
shading flat
%caxis([-10 10]);
%axis image

%set(gca,'XLim',[-10 5])
%set(gca,'YLim',[0 0.02])
xlabel('$x/\delta_0$','interpreter','latex','fontsize',14)
ylabel('$y/\delta_0$','interpreter','latex','fontsize',14)

if iprint==1,print -dpng vxy_T3A.png;end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
figure
nfig=nfig+1;
colormap(jet)
pcolor(X,Y,r(nr).p'-p_ref); 
hold on
shading interp
%caxis([-1 1]);
%axis image

%set(gca,'XLim',[-10 5])
%set(gca,'YLim',[0 0.02])
xlabel('$x/\delta_0$','interpreter','latex','fontsize',14)
ylabel('$y/\delta_0$','interpreter','latex','fontsize',14)

if iprint==1,print -dpng pxy_T3A.png;end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
figure
nfig=nfig+1;
colormap(parula)
pcolor(X,Y,r(nr).rho'); 
hold on
shading interp
%caxis(rho_ref+[-0.01 0.]);
%axis image

%set(gca,'XLim',[-20 10])
%set(gca,'YLim',[0 0.02])
xlabel('$x/\delta_0$','interpreter','latex','fontsize',14)
ylabel('$y/\delta_0$','interpreter','latex','fontsize',14)
set(gca,'layer','top')

if iprint==1,print -dpng rhoxy_T3A.png;end
