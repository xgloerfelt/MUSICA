clear all, close all
rep_scan='/home/xavier/SCAN_TBL/';
mycolor
iprint=0;

rep='./';
%rep='SPLEEN_fine_Re70k_M0p95/';
%rep='SPLEEN_coarse_Re70k_M0p95/';

%========================================================================
% flow conditions
% ===============
gam=1.4;
read_info

% pitch
% =====
gap=32.950e-3/L_ref;
% reference length is the chord C=52.28mm for SPLEEN

% ratio C/C_ax:
rax=52.28/47.614;

% read grid
% =========
read_grid

% Number of points
% ================
cpt=0;
for nbl=1:nbloc
    cpt=cpt+bl(nbl).nx*bl(nbl).ny;
end
cpt

%return
% read check planes
% =================
disp(['read plane']);

for nbl=1:nbloc
    f1= fopen([rep 'plane_001_bl' num2str(nbl) '.bin'],'r');
    frewind(f1);

    nrecord=4;
    nvar=9;
    var=zeros(bl(nbl).nx,bl(nbl).ny);
    
    % var: uu vv ww prs Tmp rho div Mach vort drho/dx drho/dy
    for n=1:nrecord    
        for m=1:nvar
            var = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
            if m==1 ,bl(nbl).r(n).u=var;end
            if m==2 ,bl(nbl).r(n).v=var;end
            if m==3 ,bl(nbl).r(n).w=var;end
            if m==4 ,bl(nbl).r(n).p=var;end
            if m==5 ,bl(nbl).r(n).T=var;end
            if m==6 ,bl(nbl).r(n).rho=var;end
            if m==7 ,bl(nbl).r(n).div=var;end
            if m==8 ,bl(nbl).r(n).M=var;end
            if m==9 ,bl(nbl).r(n).drhody=var;end
        end    
    end
    fclose(f1);
end

%========================================================================
% PLOT INSTANTANEOUS FIELDS
%========================================================================
% # of record
nr=4;

% Mach number
% ===========
figure
colormap(jet)
%axes('units','centimeters','position',[1.5 1.3 9.5 ly]);
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
for n=0:2
    for nbl=1:nbloc
        pcolor(bl(nbl).X,bl(nbl).Y+n*gap,bl(nbl).r(nr).M); 
    end
end
shading interp
axis image
caxis([0 1.2])
% fill profile:
for n=0:2
    h=fill(Xb,Yb+n*gap,'k');
    set(h,'facecolor',[0.7 0.7 0.7])
end
%set(gca,'XLim',[-0.5 2])
%set(gca,'YLim',[0.1 0.1+2*gap])
xlabel('$x/C$','interpreter','latex','fontsize',14)
ylabel('$y/C$','interpreter','latex','fontsize',14)

if iprint==1,print -dpng Mach.png,end

figure
colormap(jet)
%axes('units','centimeters','position',[1.5 1.3 9.5 ly]);
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
for n=-1:0
    for nbl=1:nbloc
        pcolor(bl(nbl).X*rax,(bl(nbl).Y+n*gap)*rax,bl(nbl).r(nr).p); 
    end
end
shading interp
axis image
%caxis([0 1.2])
% fill profile:
for n=-1:0
    h=fill(Xb*rax,(Yb+n*gap)*rax,'k');
    set(h,'facecolor',[0.7 0.7 0.7])
end

line([1.5 1.5],[-1.3172 0.0637],'color','m','linewidth',2,'linestyle','-')

%set(gca,'XLim',[-0.5 2])
%set(gca,'YLim',[0.1 0.1+2*gap])
xlabel('$x/C_{ax}$','interpreter','latex','fontsize',14)
ylabel('$y/C_{ax}$','interpreter','latex','fontsize',14)

if iprint==1,print -dpng press.png,end

% Schlieren (drho/dy)
% ===================
figure
colormap(gray)
%axes('units','centimeters','position',[1.5 1.3 9.5 ly]);
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
for n=0:2
    for nbl=1:nbloc
        pcolor(bl(nbl).X,bl(nbl).Y+n*gap,bl(nbl).r(nr).drhody); 
    end
end
shading interp
axis image
caxis([-5 5])
% fill profile:
for n=0:2
    h=fill(Xb,Yb+n*gap,'k');
    set(h,'facecolor','c')
end
set(gca,'XLim',[-0.5 2])
set(gca,'YLim',[0.1 1.2])
xlabel('$x/C$','interpreter','latex','fontsize',14)
ylabel('$y/C$','interpreter','latex','fontsize',14)

if iprint==1,print -dpng drhoy.png,end

%========================================================================
% PLOT MEAN FIELDS
%========================================================================

% read time-averaged fields
% =========================
disp(['read stats']);
for nbl=1:nbloc
    % read files stats1 (first slot of statistics)
    f1= fopen([rep 'stats1_bl' num2str(nbl) '.bin'],'r');
    frewind(f1);
    bl(nbl).RHO0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).U0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).V0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).W0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).P0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).T0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    for kk=1:5
        dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    end
    bl(nbl).U2 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).V2 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).W2 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).UV = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    fclose(f1);
    bl(nbl).uu=bl(nbl).U2-bl(nbl).U0.^2;
    bl(nbl).vv=bl(nbl).V2-bl(nbl).V0.^2;
    bl(nbl).ww=bl(nbl).W2-bl(nbl).W0.^2;
    bl(nbl).uv=bl(nbl).UV-bl(nbl).U0.*bl(nbl).V0;
    bl(nbl).urms=sqrt(bl(nbl).uu);
    bl(nbl).vrms=sqrt(bl(nbl).vv);
    bl(nbl).wrms=sqrt(bl(nbl).ww);
 
    % read files stats2 (second slot of statistics)
    f1= fopen([rep 'stats2_bl' num2str(nbl) '.bin'],'r');
    frewind(f1);
    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).c0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).M0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    fclose(f1);
    clear dum
end

% mean Mach number
% ================

fig=figure;
colordef(fig,'none');
whitebg(fig,'w');
orient portrait;
set(fig,'papertype','a4letter');
set(fig,'units','centimeters','paperunits','centimeters');
set(fig,'paperposition',[1. 1. 15 15]);
set(fig,'position',[1. 1. 15 15]);
colormap(jet)

load([rep_scan 'SPLEEN/win_PIV.dat'])

% $$$ for n=-2:1
% $$$     for nbl=1:nbloc
% $$$         for i=1:bl(nbl)%nx
% $$$             for i=1:bl(nbl)%nx
% $$$                 if ()
% $$$                 end
% $$$             end
% $$$         end
% $$$     end
% $$$ end

%mask = createMask(h);

%axes('units','centimeters','position',[1.5 1.3 9.5 ly]);
pcolor(xf,yf,Pf);
hold on
VV=[0.7 0.8 0.9 1]
for n=-2:1
    for nbl=1:nbloc
        pcolor(bl(nbl).X*rax,(bl(nbl).Y+n*gap)/gap,bl(nbl).M0); 
        contour(bl(nbl).X*rax,(bl(nbl).Y+n*gap)/gap,bl(nbl).M0,VV,'color','k'); 
    end
end
plot(win_PIV(:,1),win_PIV(:,2),'k','linewidth',2)
shading interp

%roi=drawpolyline('Position',win_PIV);shading interp
%mask = createMask(h);

%axis image
caxis([0.4 1.1])
% fill profile:
for n=-2:1
    h=fill(Xb*rax,(Yb+n*gap)/gap,'w');
    %set(h,'facecolor',[0.7 0.7 0.7])
end
set(gca,'XLim',[0.3 2.1])
set(gca,'YLim',[-1.9 0.6])
xlabel('$x/C_{ax}$','interpreter','latex','fontsize',14)
ylabel('$y/g$','interpreter','latex','fontsize',14)
set(gca,'layer','top')

if iprint==1,print -dpng M_mean.png,end

% compute isentropic Mach number
% ==============================
for nbl=1:nbloc;
    bl(nbl).Mis=sqrt(abs((bl(nbl).P0/p_ref).^(-(gam-1)/gam)-1.)*2/(gam-1));
end

% VKI experiments
% --------------
load Mis_Re70_M0p95.dat
xe=Mis_Re70_M0p95(:,1);
xe(1:19)=-xe(1:19);
pe=Mis_Re70_M0p95(:,3);
Mise=sqrt(abs((pe).^(-(gam-1)/gam)-1.)*2/(gam-1));

figure
plot(xe,Mise,'ko','markerfacecolor','k')
hold on
plot(bl(3).X(:,1)*rax,bl(3).Mis(:,1),'k','linewidth',2);
plot(bl(4).X(:,1)*rax,bl(4).Mis(:,1),'k','linewidth',2);
plot(bl(7).X(:,1)*rax,bl(7).Mis(:,1),'k','linewidth',2);
plot(bl(6).X(:,1)*rax,bl(6).Mis(:,1),'k','linewidth',2);

% save Mis
xax=[bl(3).X(:,1);bl(4).X(:,1);bl(7).X(:,1);bl(6).X(:,1)]*rax;
Mis=[bl(3).Mis(:,1);bl(4).Mis(:,1);bl(7).Mis(:,1);bl(6).Mis(:,1)];
save([rep 'Mis.mat'],'xax','Mis')

set(gca,'XLim',[-0.1 1.1])
set(gca,'YLim',[0. 1.2])
xlabel('$x/C_{ax}$','interpreter','latex','fontsize',14)
ylabel('$M_{is}$','interpreter','latex','fontsize',14)
grid on

% inlet quantities
% ================
rho1=0.5*(mean(bl(1).RHO0(1,:))+mean(bl(2).RHO0(1,:)))
c1=0.5*(mean(bl(1).c0(1,:))+mean(bl(2).c0(1,:)))
M1=0.5*(mean(bl(1).M0(1,:))+mean(bl(2).M0(1,:)))
U1=0.5*(mean(bl(1).U0(1,:))+mean(bl(2).U0(1,:)))
V1=0.5*(mean(bl(1).V0(1,:))+mean(bl(2).V0(1,:)))
Unorm1=sqrt(U1^2+V1^2)
M1*c1

rho2=0.5*(mean(bl(8).RHO0(bl(8).nx,:))+mean(bl(9).RHO0(bl(9).nx,:)))
c2=0.5*(mean(bl(8).c0(bl(8).nx,:))+mean(bl(9).c0(bl(9).nx,:)))
M2=0.5*(mean(bl(8).M0(bl(8).nx,:))+mean(bl(9).M0(bl(9).nx,:)))
U2=0.5*(mean(bl(8).U0(bl(8).nx,:))+mean(bl(9).U0(bl(9).nx,:)))
V2=0.5*(mean(bl(8).V0(bl(8).nx,:))+mean(bl(9).V0(bl(9).nx,:)))
Unorm2=sqrt(U2^2+V2^2)
M2*c2


return











if istats==1

%return
% $$$ rep='comp/';
% $$$ read_stats
% $$$ for nbl=1:nbloc;
% $$$     bl(nbl).P0c=bl(nbl).P0*0.;
% $$$ end
%rep='./';
read_stats

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%M1=mean(sqrt(u(185:201,33).^2+v(185:201,33).^2)./c(185:201,33));

% mean Mach
for nbl=1:nbloc;
    bl(nbl).M01=sqrt(bl(nbl).U0.^2+bl(nbl).V0.^2)/c_ref;
    bl(nbl).M02=sqrt(bl(nbl).U0.^2+bl(nbl).V0.^2)./bl(nbl).c0;
    ff=1.+0.5*(gam-1.)*bl(nbl).M0.^2;
    bl(nbl).po=bl(nbl).P0.*ff.^(gam/(gam-1.));
    ff=1.+0.5*(gam-1.)*bl(nbl).M01.^2;
    bl(nbl).po1=1./ff.^(gam/(gam-1.));
    ff=1.+0.5*(gam-1.)*bl(nbl).M02.^2;
    bl(nbl).po2=1./ff.^(gam/(gam-1.));
    bl(nbl).Mis=sqrt(abs((bl(nbl).P0/p_ref).^(-(gam-1)/gam)-1.)*2/(gam-1));
end

po1=0.5*(mean(bl(1).po(1,:))+mean(bl(2).po(1,:)))

%po1=p_ref+0.5*16*3

%for nbl=1:nbloc;
%    bl(nbl).Mis=sqrt(abs((bl(nbl).P0/po1).^(-(gam-1)/gam)-1.)*2/(gam-1));
%end

figure
nfig=1;
colormap(jet)
if cas==5,colormap(parula),end
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
cmin=-1e5;%*20;
cmax= 1e5;%*20;
for nbl=1:nbloc;
    pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).M0); 
    shading interp
    %shading flat
end
for nbl=1:nbloc;
    pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).M0); 
    shading interp
    %shading flat
end
%caxis(1+[-0.2 0.2])

c_ref
c1=0.5*(mean(bl(1).c0(1,:))+mean(bl(2).c0(1,:)))
%M1=0.5*(mean(bl(1).M01(1,:))+mean(bl(2).M01(1,:)))
%M1=0.5*(mean(bl(1).M02(1,:))+mean(bl(2).M02(1,:)))
M1=0.5*(mean(bl(1).M0(1,:))+mean(bl(2).M0(1,:)))
U1=0.5*(mean(bl(1).U0(1,:))+mean(bl(2).U0(1,:)))
V1=0.5*(mean(bl(1).V0(1,:))+mean(bl(2).V0(1,:)))


%M2=0.5*(mean(bl(8).M01(bl(8).nx,:))+mean(bl(9).M01(bl(9).nx,:)))
%M2=0.5*(mean(bl(8).M02(bl(8).nx,:))+mean(bl(9).M02(bl(9).nx,:)))
M2=0.5*(mean(bl(8).M0(bl(8).nx,:))+mean(bl(9).M0(bl(9).nx,:)))

M3=0.5*(mean(bl(8).M0(bl(8).nx-70,:))+mean(bl(9).M0(bl(9).nx-70,:)))

Mis1=0.5*(mean(bl(1).Mis(1,:))+mean(bl(2).Mis(1,:)))
Mis2=0.5*(mean(bl(8).Mis(bl(8).nx,:))+mean(bl(9).Mis(bl(9).nx,:)))
c2=0.5*(mean(bl(8).c0(bl(8).nx,:))+mean(bl(9).c0(bl(9).nx,:)))


c2is=c_ref*(1+0.2*0.99^2)^(-0.5)

%return

P1=0.5*(mean(bl(1).P0(1,:))+mean(bl(2).M0(1,:)))/p_ref
P2=0.5*(mean(bl(8).P0(bl(8).nx,:))+mean(bl(9).M0(bl(9).nx,:)))/p_ref

Mi_target=0.801;
P2_target=(1+0.5*(gam-1)*Mi_target^2)^(-gam/(gam-1))

Mi_target=0.7;
P2_target=(1+0.5*(gam-1)*Mi_target^2)^(-gam/(gam-1))

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% inlet turb

nys2=round(bl(2).ny/2);

vi=M1*c1;
figure
plot(bl(1).X(:,nys2),bl(1).urms(:,nys2)/vi,'r')
hold on
plot(bl(2).X(:,nys2),bl(2).urms(:,nys2)/vi,'r')

aa=0.75;
aa=1;
plot(bl(1).X(:,nys2),bl(1).vrms(:,nys2)/vi/aa,'b')
plot(bl(2).X(:,nys2),bl(2).vrms(:,nys2)/vi/aa,'b')

plot(bl(1).X(:,nys2),bl(1).wrms(:,nys2)/vi/aa,'g')
plot(bl(2).X(:,nys2),bl(2).wrms(:,nys2)/vi/aa,'g')

y1=0.005;
y2=0.04;
% $$$ 
% $$$ line([bl(1).X( 20,nys2) bl(1).X( 20,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ line([bl(1).X( 80,nys2) bl(1).X( 80,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ 
% $$$ line([bl(3).X( 40,nys2) bl(3).X( 40,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ line([bl(3).X(100,nys2) bl(3).X(100,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ line([bl(3).X(160,nys2) bl(3).X(160,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ line([bl(3).X(220,nys2) bl(3).X(220,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ line([bl(3).X(280,nys2) bl(3).X(280,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ line([bl(3).X(340,nys2) bl(3).X(340,nys2)],[y1 y2],'color','k','linestyle','--')
% $$$ line([bl(3).X(390,nys2) bl(3).X(390,nys2)],[y1 y2],'color','k','linestyle','--')
 
%set(gca,'YLim',[y1 y2])

figure
plot(bl(1).U0(1,:),bl(1).Y(1,:),'b')
hold on
plot(bl(2).U0(1,:),bl(2).Y(1,:),'b')
xlabel('U0')

figure
plot(bl(1).V0(1,:),bl(1).Y(1,:),'r')
hold on
plot(bl(2).V0(1,:),bl(2).Y(1,:),'r')
xlabel('V0')

figure
colormap(jet)
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
for nbl=1:nbloc;
    pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).urms);
    pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).urms);
    %shading interp
    shading flat
    %shading faceted;;
end
caxis([0 20])
figure
colormap(jet)
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
for nbl=1:nbloc;
    pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).vrms);
    pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).vrms);
    %shading interp
    shading flat
    %shading faceted;;
end
caxis([0 20])
figure
colormap(jet)
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
for nbl=1:nbloc;
    pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).wrms);
    pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).wrms);
    %shading interp
    shading flat
    %shading faceted;;
end
caxis([0 20])


figure
plot(bl(1).M0(1,:),bl(1).Y(1,:),'b')
hold on
plot(bl(2).M0(1,:),bl(2).Y(1,:),'b')
plot(bl(8).M0(1,:),bl(8).Y(1,:),'r')
plot(bl(9).M0(1,:),bl(9).Y(1,:),'r')
xlabel('Mach')

po1=0.5*(mean(bl(1).po1(1,:))+mean(bl(2).po1(1,:)))
po1=0.5*(mean(bl(1).po2(1,:))+mean(bl(2).po2(1,:)))
po1=0.5*(mean(bl(1).po(1,:))+mean(bl(2).po(1,:)))

figure
plot(bl(1).po(1,:),bl(1).Y(1,:),'b')
hold on
plot(bl(2).po(1,:),bl(2).Y(1,:),'b')
xlabel('po_{in}')

end
%return

ang=33.;
%ang=32.3;
ratio=1.2065;
ratio=1.18;
%ratio=1.;
for nbl=1:nbloc;
    bl(nbl).r(nr).P=286.07*bl(nbl).r(nr).rho.*bl(nbl).r(nr).T;
    bl(nbl).r(nr).P=bl(nbl).r(nr).p;
    bl(nbl).X1=(bl(nbl).X*cos(ang*pi/180)-bl(nbl).Y*sin(ang*pi/180))/ratio;
    bl(nbl).Y1=(bl(nbl).X*sin(ang*pi/180)+bl(nbl).Y*sin(ang*pi/180))/ratio;
    bl(nbl).X2=(bl(nbl).X*cos(ang*pi/180)-(gap+bl(nbl).Y)*sin(ang*pi/180))/ratio;
    bl(nbl).Y2=(bl(nbl).X*sin(ang*pi/180)+(gap+bl(nbl).Y)*sin(ang*pi/180))/ratio;
    bl(nbl).Mi=sqrt(abs((bl(nbl).r(nr).p/p_ref).^(-(gam-1)/gam)-1.)*2/(gam-1));
    if istats==1,bl(nbl).Mi0=sqrt(abs((bl(nbl).P0/p_ref).^(-(gam-1)/gam)-1.)*2/(gam-1));end
% $$$     bl(nbl).Mi0c=sqrt(abs((bl(nbl).P0c/p_ref).^(-(gam-1)/gam)-1.)*2/(gam-1));
end


% $$$ load exp_vki.dat
% $$$ Xe=exp_vki(:,1);
% $$$ Mi1=exp_vki(:,2);
% $$$ PsPo1=exp_vki(:,3);
% $$$ Mi2=exp_vki(:,4);
% $$$ PsPo2=exp_vki(:,5);
% $$$ 
% $$$ load elsa1_vki.dat
% $$$ X_1=elsa1_vki(:,1);
% $$$ Y_1=elsa1_vki(:,2);
% $$$ Mi_1=elsa1_vki(:,3);
% $$$ X_1=reshape(X_1,[385,33]);
% $$$ Mi_1=reshape(Mi_1,[385,33]);
% $$$ 
% $$$ load elsa2_vki.dat
% $$$ X_2=elsa2_vki(:,1);
% $$$ Y_2=elsa2_vki(:,2);
% $$$ Mi_2=elsa2_vki(:,3);
% $$$ X_2=reshape(X_2,[385,33]);
% $$$ Mi_2=reshape(Mi_2,[385,33]);

load Mis_Re65_M0p7.dat
xe1=Mis_Re65_M0p7(:,1);
se1=Mis_Re65_M0p7(:,2);
pe1=Mis_Re65_M0p7(:,3);

xe1(1:19)=-xe1(1:19);

load Mis_Re70_M0p95.dat
xe=Mis_Re70_M0p95(:,1);
se=Mis_Re70_M0p95(:,2);
pe=Mis_Re70_M0p95(:,3);

% $$$ load Mis_Re70_M0p7.dat
% $$$ xe=Mis_Re70_M0p7(:,1);
% $$$ se=Mis_Re70_M0p7(:,2);
% $$$ pe=Mis_Re70_M0p7(:,3);

xe(1:19)=-xe(1:19);

gam=1.4;
Mise1=sqrt(abs((pe1).^((gam-1)/gam)-1.)*2/(gam-1));
Mise=sqrt(abs((pe).^(-(gam-1)/gam)-1.)*2/(gam-1));
%    bl(nbl).Mis=sqrt(abs((bl(nbl).P0/po1).^(-(gam-1)/gam)-1.)*2/(gam-1));

%close all
figure
plot(xe1,Mise1,'co','markerfacecolor','k')
hold on
plot(xe,Mise,'ko','markerfacecolor','k')

plot(bl(3).X(:,1)*rax,bl(3).Mi0(:,1),'k','linewidth',2);
plot(bl(4).X(:,1)*rax,bl(4).Mi0(:,1),'k','linewidth',2);
plot(bl(7).X(:,1)*rax,bl(7).Mi0(:,1),'k','linewidth',2);
plot(bl(6).X(:,1)*rax,bl(6).Mi0(:,1),'k','linewidth',2);


figure
%plot(X_1(70:321,1),Mi_1(70:321,1),'r--')
%hold on
%plot(X_2(133:321,1),Mi_2(133:321,1),'g--')
%rax=1;
aa=0.33616;%4005-0.01;

plot(aa+bl(3).X2(:,1)*rax,bl(3).Mi(:,1),'b');
hold on
plot(aa+bl(4).X2(:,1)*rax,bl(4).Mi(:,1),'b');
plot(aa+bl(7).X2(:,1)*rax,bl(7).Mi(:,1),'b');
plot(aa+bl(6).X1(:,1)*rax,bl(6).Mi(:,1),'b');
if istats==1,
    plot(aa+bl(3).X2(:,1)*rax,bl(3).Mi0(:,1),'k','linewidth',2);
    plot(aa+bl(4).X2(:,1)*rax,bl(4).Mi0(:,1),'k','linewidth',2);
    plot(aa+bl(7).X2(:,1)*rax,bl(7).Mi0(:,1),'k','linewidth',2);
    plot(aa+bl(6).X1(:,1)*rax,bl(6).Mi0(:,1),'k','linewidth',2);
% $$$     plot(aa+bl(3).X2(:,1)*rax,bl(3).Mi0c(:,1),'g-.');
% $$$     plot(aa+bl(4).X2(:,1)*rax,bl(4).Mi0c(:,1),'g-.');
% $$$     plot(aa+bl(7).X2(:,1)*rax,bl(7).Mi0c(:,1),'g-.');
% $$$     plot(aa+bl(6).X1(:,1)*rax,bl(6).Mi0c(:,1),'g-.');
end

%plot(Xe,Mi1,'mo')
%plot(Xe,Mi2,'ms')

% $$$ load ~/SCAN_TBL/LS59/Mis_RG2_trans.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_GO2_trans.dat        
% $$$ load ~/SCAN_TBL/LS59/Mis_BS_trans.dat        
% $$$ 
% $$$ load ~/SCAN_TBL/LS59/Mis_GO_M1p050.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_GO_M1p133.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_GO_M1p159.dat
% $$$ 
% $$$ %plot(Mis_RG2_trans(:,1),Mis_RG2_trans(:,2),'ro','markersize',6,'markerfacecolor','r')
% $$$ plot(Mis_GO2_trans(:,1),Mis_GO2_trans(:,2),'rs','markersize',6,'markerfacecolor','r')
% $$$ plot(Mis_BS_trans(:,1),Mis_BS_trans(:,2),'r^','markersize',6)

% $$$ plot(Mis_GO_M1p050(:,1),Mis_GO_M1p050(:,2),'bs','markersize',6,'markerfacecolor','b')
% $$$ plot(Mis_GO_M1p133(:,1),Mis_GO_M1p133(:,2),'gs','markersize',6,'markerfacecolor','g')
% $$$ plot(Mis_GO_M1p159(:,1),Mis_GO_M1p159(:,2),'ms','markersize',6,'markerfacecolor','m')

% $$$ load ~/SCAN_TBL/LS59/Mis_RG_sub.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_GO_sub.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_BS_sub.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_OX_sub.dat 
% $$$ 
% $$$ %plot(Mis_RG_sub(:,1),Mis_RG_sub(:,2),'ko','markersize',6,'markerfacecolor','b')
% $$$ plot(Mis_GO_sub(:,1),Mis_GO_sub(:,2),'ks','markersize',6,'markerfacecolor','b')
% $$$ %plot(Mis_BS_sub(:,1),Mis_BS_sub(:,2),'kv','markersize',6,'markerfacecolor','b')
% $$$ %plot(Mis_OX_sub(:,1),Mis_OX_sub(:,2),'k^','markersize',6,'markerfacecolor','b')

% $$$ load ~/SCAN_TBL/LS59/Mis_exp_gehrer.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_RANS_gehrer.dat
% $$$ 
% $$$ Mi_exp_gehrer=sqrt(abs((Mis_exp_gehrer(:,2)).^(-0.4/1.4)-1.)*2/0.4);
% $$$ Mi_RANS_gehrer=sqrt(abs((Mis_RANS_gehrer(:,2)).^(-0.4/1.4)-1.)*2/0.4);
% $$$ 
% $$$ plot(Mis_exp_gehrer(:,1),Mi_exp_gehrer,'ks','markersize',6,'markerfacecolor','g')
% $$$ plot(Mis_RANS_gehrer(:,1),Mi_RANS_gehrer,'g+','markersize',6,'markerfacecolor','g')
% $$$ 
% $$$ load ~/SCAN_TBL/LS59/Mis_Sanz_blade3.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_Sanz_blade4.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_Sanz_blade5.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_Sieverding.dat
% $$$ load ~/SCAN_TBL/LS59/Mis_Sanz_RANS.dat
% $$$ 
% $$$ plot(Mis_Sanz_blade3(:,1),Mis_Sanz_blade3(:,2),'k^','markersize',6,'markerfacecolor','g')
% $$$ plot(Mis_Sanz_blade4(:,1),Mis_Sanz_blade4(:,2),'ks','markersize',6,'markerfacecolor','g')
% $$$ plot(Mis_Sanz_blade5(:,1),Mis_Sanz_blade5(:,2),'kv','markersize',6,'markerfacecolor','g')
% $$$ plot(Mis_Sieverding(:,1),Mis_Sieverding(:,2),'ko','markersize',6)
% $$$ plot(Mis_Sanz_RANS(:,1),Mis_Sanz_RANS(:,2),'g+','markersize',6,'markerfacecolor','g')

set(gca,'XLim',[0-0.05 1+0.05])
set(gca,'YLim',[0 1.3])
set(gca,'Fontsize',12)
xlabel('$X/C$','interpreter','latex','Fontsize',14)
ylabel('$M_{is}$','interpreter','latex','Fontsize',14)
