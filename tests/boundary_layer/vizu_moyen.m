% ==================
% visu Champs moyens
% ==================
ouv_fig(nfig,19,11);
nfig=nfig+1;

lx=X(nx,1)-X(1,1);
ly=Y(1,ny)-Y(1,1);
lx=ly*4;
li=9.;
L=Lref;

axes('units','centimeters','position',[2. 9. li 2*li*ly/lx]);
%figure
pcolor(X/L,Y/L,U0);
shading faceted;
shading interp;
cmin=0;
cmax=U_ref;
caxis([cmin cmax]);
xlabel('$x/\delta_{in}$','interpreter','latex','Fontsize',12)
ylabel('$y/\delta_{in}$','interpreter','latex','Fontsize',12)
set(gca,'Fontsize',12)
title('$U_0$','interpreter','latex')
colorbar

axes('units','centimeters','position',[13. 9. li 2*li*ly/lx]);
%figure
pcolor(X/L,Y/L,V0);
shading faceted;
shading interp;
cmin=-500/100*Mach;
cmax=+500/100*Mach;
caxis([cmin cmax]);
xlabel('$x/\delta_{in}$','interpreter','latex','Fontsize',12)
ylabel('$y/\delta_{in}$','interpreter','latex','Fontsize',12)
set(gca,'Fontsize',12)
title('$V_0$','interpreter','latex')
colorbar

axes('units','centimeters','position',[2. 2. li 2*li*ly/lx]);
pcolor(X/L,Y/L,T0);
shading interp;
pmoy=mean(mean(P0));
cmin=pmoy-5000/1;
cmax=pmoy+5000/1;
cmin=T_ref-1;
cmax=T_ref+1;
caxis([cmin cmax]);
xlabel('$x/\delta_{in}$','interpreter','latex','Fontsize',12)
ylabel('$y/\delta_{in}$','interpreter','latex','Fontsize',12)
set(gca,'Fontsize',12)
title('$T_0$','interpreter','latex')
colorbar

axes('units','centimeters','position',[13. 2. li 2*li*ly/lx]);
pcolor(X/L,Y/L,RHO0);
shading interp;
cmin=rho_ref-0.01;
cmax=rho_ref+0.01;
caxis([cmin cmax]);
%axis image
xlabel('$x/\delta_{in}$','interpreter','latex','Fontsize',12)
ylabel('$y/\delta_{in}$','interpreter','latex','Fontsize',12)
set(gca,'Fontsize',12)
title('$\rho_0$','interpreter','latex')
colorbar
if iprint==1,print -djpeg100 moyen.jpg,end

return

% ==================
% visu Champs rms
% ==================
ouv_fig(nfig,19,11);
nfig=nfig+1;

lx=ly*4;
li=9.;
L=Lref;

%figure
axes('units','centimeters','position',[2. 9. li 2*li*ly/lx]);
pcolor(X/L,Y/L,urms);
shading interp;
cmin=0;
cmax=1;
caxis([cmin cmax]);
xlabel('$x/\delta_{in}$','interpreter','latex','Fontsize',12)
ylabel('$y/\delta_{in}$','interpreter','latex','Fontsize',12)
set(gca,'Fontsize',12)
title('$U_0$','interpreter','latex')
colorbar

axes('units','centimeters','position',[13. 9. li 2*li*ly/lx]);
pcolor(X/L,Y/L,vrms);
shading interp;
cmin=0;
cmax=0.5;
caxis([cmin cmax]);
xlabel('$x/\delta_{in}$','interpreter','latex','Fontsize',12)
ylabel('$y/\delta_{in}$','interpreter','latex','Fontsize',12)
set(gca,'Fontsize',12)
title('$V_0$','interpreter','latex')
colorbar

axes('units','centimeters','position',[2. 2. li 2*li*ly/lx]);
pcolor(X/L,Y/L,uv);
shading interp;
cmin=0;
cmax=60;
%caxis([cmin cmax]);
xlabel('$x/\delta_{in}$','interpreter','latex','Fontsize',12)
ylabel('$y/\delta_{in}$','interpreter','latex','Fontsize',12)
set(gca,'Fontsize',12)
title('$T_0$','interpreter','latex')
colorbar
