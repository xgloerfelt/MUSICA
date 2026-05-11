clear all, close all


rep='./';

ixz=0;

% flow conditions
read_info
% TO BE ADDED IN info.ini
isolver=2;
ngh=5;
L_scale=1e-3;

gam=1.4;
rg=287.06;
iold=0;

is_curv3=0;
% read grid
% =========
read_grid3

% adim
L_ref=52.28e-3;
for nbl=1:nbloc;
    bl(nbl).X=bl(nbl).X/L_ref;
    bl(nbl).Y=bl(nbl).Y/L_ref;
    bl(nbl).Z=bl(nbl).Z/L_ref;
end
gap=32.950/52.28;
rax=52.28/47.614;
Lz=bl(1).Z(end)-bl(1).Z(1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% cas 1: velocity u
% cas 2: velocity v
% cas 3: velocity w
% cas 4: pressure
% cas 5: temperature
% cas 6: density
% cas 7: div
% cas 8: Mach
% cas 9: vorticity
% cas 10: cfli
% cas 11: cflj
cas=8;

% # of record
% ===========
nr=4;

% # of plane
% ===========
npl=1;

% include averaged stats
% ======================
istats=1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% read check planes
repp=rep;
read_plane

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Background grid
xmax=0.;
ymax=0.;
xmin=1e5;
ymin=1e5;

for nbl=1:nbloc,  
  xmin=min(min(min(bl(nbl).X)),xmin);
  xmax=max(max(max(bl(nbl).X)),xmax);
  ymin=min(min(min(bl(nbl).Y)),ymin);
  ymax=max(max(max(bl(nbl).Y)),ymax);
end

pasx=(xmax-xmin)/100;
pasy=(ymax-ymin)/100;
xf=[xmin:pasx:xmax];
yf=[ymin:pasy:ymax];
nxf=length(xf);
nyf=length(yf);
Pf=zeros(nyf,nxf);
for i=1:nxf,for j=1:nyf,Pf(j,i)=NaN;end,end

c0=336.37;
c0=c_ref;
um=77.6218/c_ref;
vm=44.8150;

if cas==1,
    cmin=-U_ref;
    cmax=2*U_ref;
    cmin=-0.5;
    cmax= 0.5;
    %cmax=1.;
    %cmin=cos(30*pi/180)*U_ref-0.1;
    %cmax=cos(30*pi/180)*U_ref+0.1;
    %cmin=um-5/c_ref;
    %cmax=um+5/c_ref;
elseif cas==2,
    cmin=-10-20;
    cmax= 10-20;
    cmin=-100;
    cmax= 40;
    %cmin=vm-5;
    %cmax=vm+5;
elseif cas==3,
    cmin=-10;
    cmax= 10;
elseif cas==4,
    cmin=(0.87-0.1)*p_ref;
    cmax=(0.92+0.1)*p_ref;
    cmin=0.8*p_ref;
    cmax=p_ref;
    cmin=-1;
    cmax= 1;
elseif cas==5,
    cmin=T_ref-1;
    cmax=T_ref;
    %cmin=-100;
    %cmax=100;
elseif cas==6,
    cmin=rho_ref-10;
    cmax=rho_ref+2;
elseif cas==7,
    cmin=-1e3;
    cmax= 1e3;
    cmin=-1e5/20;
    cmax= 1e5/20;
elseif cas==8,
    cmin=0.;
    cmax=1.5;
    cmax=1;
elseif cas==9,
    cmin=-1e6/4;
    cmax= 1e6/4;
elseif cas==10,
    cmin=-100;
    cmax= 100;
    %cmin=-1e7;
    %cmax= 1e7;
    %cmin=0;
    %cmax=2;
elseif cas==11,
    cmin=0;
    cmax=2;
    cmin=-4000;
    cmax=2000;
    cmin=-4;
    cmax=2;
end

lx=10;
ly=5;

% blade coordinate
%Xb=[bl(3).X(:,1);bl(5).X(:,1);bl(7).X(:,1);bl(4).X(:,1)];
%Yb=[bl(3).Y(:,1);bl(5).Y(:,1);bl(7).Y(:,1);bl(4).Y(:,1)];

Xb=[bl(3).X(:,1);bl(4).X(:,1);bl(7).X(:,1);bl(6).X(:,1)];
Yb=[bl(3).Y(:,1);bl(4).Y(:,1);bl(7).Y(:,1);bl(6).Y(:,1)-gap];

% Number of points
% ================
cpt=0;
for nbl=1:nbloc
    cpt=cpt+bl(nbl).nx*bl(nbl).ny;
end
cpt=cpt*bl(nbl).nz*1e-6;
disp(['number of points: ' num2str(cpt) ' millions'])

cpt=0;
for nbl=1:nbloc
    cpt=cpt+2*bl(nbl).nx*2*bl(nbl).ny;
end
%cpt=cpt*bl(nbl).nz*1e-6;
disp(['number of points: ' num2str(cpt) ' millions'])

% $$$ figure
% $$$ colormap(jet)
% $$$ for n=1:9
% $$$ pcolor(bl(n).X,bl(n).Y,bl(n).r(4).p)
% $$$ hold on
% $$$ end
% $$$ 
% $$$ shading interp
% $$$ axis image
% $$$ %caxis([-10 10])
% $$$ %return


figure
nfig=1;
% $$$ fig = figure(nfig);
% $$$ colordef(fig,'none');
% $$$ whitebg(fig,'w');
% $$$ orient portrait;
% $$$ set(fig,'papertype','a4letter');
% $$$ set(fig,'units','centimeters','paperunits','centimeters');
% $$$ set(fig,'paperposition',[1. 1. lx+2 2*ly+3]);
% $$$ set(fig,'position',[1. 1. lx+2 2*ly+3]);
%colormap(gray)
colormap(jet)
if cas==5,colormap(parula),end
if cas==100|cas==11,colormap(gray),end
%axes('units','centimeters','position',[1.5 1.3 9.5 ly]);
pcolor(xf,yf,Pf);
shading interp
axis image
hold on
for nbl=1:nbloc;
    if cas==1 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).u/c0);end 
    if cas==2 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).v);end 
    if cas==3 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).w);end 
    if cas==4 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).p);end 
    if cas==5 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).T);end 
    if cas==6 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).rho);end 
    if cas==7 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).div);end 
    if cas==8 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).M);end 
    if cas==9 ,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).vort);end 
    if cas==10,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).ci/mu_ref);end 
    if cas==11,pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).r(nr).cj);end 
    shading interp
    shading flat
    %caxis([cmin cmax]);
end
for nbl=1:nbloc;
    if cas==1 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).u/c0);end 
    if cas==2 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).v);end 
    if cas==3 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).w);end 
    if cas==4 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).p);end 
    if cas==5 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).T);end 
    if cas==6 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).rho);end 
    if cas==7 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).div);end 
    if cas==8 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).M);end 
    if cas==9 ,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).vort);end 
    if cas==10,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).ci/mu_ref);end 
    if cas==11,pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).r(nr).cj);end 
    shading interp
    %shading flat
    %shading faceted
    %caxis([cmin cmax]);
end
for nbl=1:nbloc;
    if cas==1 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).u/c0);end 
    if cas==2 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).v);end 
    if cas==3 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).w);end 
    if cas==4 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).p);end 
    if cas==5 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).T);end 
    if cas==6 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).rho);end 
    if cas==7 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).div);end 
    if cas==8 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).M);end 
    if cas==9 ,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).vort);end 
    if cas==10,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).ci/mu_ref);end 
    if cas==11,pcolor(bl(nbl).X,bl(nbl).Y+2*gap,bl(nbl).r(nr).cj);end 
    shading interp
    %shading flat
    %shading faceted
    caxis([cmin cmax]);
end

fill(Xb,Yb,'k')
fill(Xb,Yb+gap,'k')
fill(Xb,Yb+2*gap,'k')

%set(gca,'XLim',[-0.4 1.4])
%xlabel('$X/C_{ax}$','interpreter','latex','fontsize',14)
%ylabel('$Y/C_{ax}$','interpreter','latex','fontsize',14)
xlabel('$x/C$','interpreter','latex','fontsize',14)
ylabel('$y/C$','interpreter','latex','fontsize',14)

%plot(bl(6).X(99,7),bl(6).Y(99,7),'co')
% block 4 (325,5,161)
plot(bl(4).X(49,74),bl(4).Y(49,74),'mo')

%plot(bl(3).X(5,4),bl(3).Y(5,4)+gap,'mo')

%plot(bl(6).X(406,2),bl(6).Y(406,2)+gap,'mo')
%plot(bl(6).X(331,2),bl(6).Y(331,2)+gap,'mo')

%return

%set(gca,'XLim',[-0.25 1.5])
%set(gca,'YLim',[0 1.5])

%plot(bl(6).X(60,6),bl(6).Y(60,6)+gap,'mo')

%plot(bl(7).X(594,20),bl(7).Y(594,20)+gap,'co')

%return
%line([1+0.27/0.6 1+0.27/0.6 ],[-1 1.2],'color','k','linewidth',2)
%plot(bl(8).X(80,100),bl(8).Y(80,100),'ko')

%plot(bl(7).X(100,49),bl(7).Y(100,49),'ko')
%plot(bl(7).X(100,49),bl(7).Y(100,49)+gap,'ko')

icapt=0;

if icapt==1

% measurement line
ml=27/60;
%ml=40/100;
%xe=0.8504+ml;
xe=max(max(Xb))+ml
line([xe xe],[-0.5 1.5],'color','k','linewidth',2)

% fine BS
iml=bl(8).nx-65; % 135
% fine GO
iml=152;
% coarse GO
%iml=76;
% coarse BS
%iml=69;

for j=2:bl(8).ny
line([bl(8).X(iml,j-1) bl(8).X(iml,j)],[bl(8).Y(iml,j-1) bl(8).Y(iml,j)],'color','w','linewidth',2)
end
for j=2:bl(9).ny
line([bl(9).X(iml,j-1) bl(9).X(iml,j)],[bl(9).Y(iml,j-1) bl(9).Y(iml,j)],'color','w','linewidth',2)
end

% Capteur wake
Xc(1)=0.8496;
Yc(1)=0.1634;
Xc(2)=0.8563;
Yc(2)=0.1401;

capt_beg=[0.84,0.17];
capt_end=[1.08,-0.36];
pente=(capt_end(2)-capt_beg(2))/(capt_end(1)-capt_beg(1));
for i=1:11
    prct=i/10;
    Xc(i+2)=capt_beg(1) + prct*(capt_end(1)-capt_beg(1));
    Yc(i+2)=capt_beg(2) + (Xc(i+2)-capt_beg(1))*pente;
end


nc=length(Xc);

for n=1:nc
    plot(Xc(n),Yc(n),'ko','markerfacecolor','w')
end

% sensors in block #6
nbl=6;
for n=1:3
    % compute Euclidean distances
    distances = sqrt((bl(nbl).X-Xc(n)).^2+(bl(nbl).Y-Yc(n)).^2);
    % find the indices corresponding to smallest distance
    [ic(n),jc(n)]=find(distances==min(min(distances)),1,'first');
    plot(bl(nbl).X(ic(n),jc(n)),bl(nbl).Y(ic(n),jc(n)),'ko','markerfacecolor','r')
end
% sensors in block #5
nbl=5;
for n=2+2:4+2
    % compute Euclidean distances
    distances = sqrt((bl(nbl).X-Xc(n)).^2+(bl(nbl).Y-Yc(n)).^2);
    % find the indices corresponding to smallest distance
    [ic(n),jc(n)]=find(distances==min(min(distances)),1,'first');
    plot(bl(nbl).X(ic(n),jc(n)),bl(nbl).Y(ic(n),jc(n)),'ko','markerfacecolor','r')
end
% sensors in block #9
nbl=9;
for n=5+2:5+2
    % compute Euclidean distances
    distances = sqrt((bl(nbl).X-Xc(n)).^2+(bl(nbl).Y-Yc(n)).^2);
    % find the indices corresponding to smallest distance
    [ic(n),jc(n)]=find(distances==min(min(distances)),1,'first');
    plot(bl(nbl).X(ic(n),jc(n)),bl(nbl).Y(ic(n),jc(n)),'ko','markerfacecolor','r')
end
% sensors in block #8
nbl=8;
for n=6+2:11+2
    % compute Euclidean distances
    distances = sqrt((bl(nbl).X-Xc(n)).^2+(bl(nbl).Y-Yc(n)).^2);
    % find the indices corresponding to smallest distance
    [ic(n),jc(n)]=find(distances==min(min(distances)),1,'first');
    plot(bl(nbl).X(ic(n),jc(n)),bl(nbl).Y(ic(n),jc(n)),'ko','markerfacecolor','r')
end

for n=1:nc
    disp([num2str(ic(n)) ' ' num2str(jc(n))])
end

return
end
%return
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù

if ixz==1

    j1=5;

    % curvilinear abscissa
    % --------------------
    % block 4
    s_4(1)=0.;
    for i=2:bl(4).nx
        % segment length
        li=sqrt((bl(4).X(i,j1)-bl(4).X(i-1,j1))^2+(bl(4).Y(i,j1)-bl(4).Y(i-1,j1))^2);
        % curvilinear abscissa
        s_4(i)=s_4(i-1)+li;
    end
    % block 4
    s_7(1)=s_4(end);
    for i=2:bl(7).nx
        % segment length
        li=sqrt((bl(7).X(i,j1)-bl(7).X(i-1,j1))^2+(bl(7).Y(i,j1)-bl(7).Y(i-1,j1))^2);
        % curvilinear abscissa
        s_7(i)=s_7(i-1)+li;
    end

    % Background grid
    smin=s_4(1);
    smax=s_7(end);

    zmax=0.;
    zmin=1e5;
    zmin=min(min(min(bl(4).Z)),zmin);
    zmax=max(max(max(bl(4).Z)),zmax);

    pass=(smax-smin)/100;
    pasz=(zmax-zmin)/100;
    sf=[smin:pass:smax];
    zf=[zmin:pasz:zmax];
    nsf=length(sf);
    nzf=length(zf);
    Pz=zeros(nzf,nsf);
    for i=1:nsf,for j=1:nzf,Pz(j,i)=NaN;end,end

    cmin=-10;
    cmax= 10;

    figure
    colormap(jet)
    pcolor(s_4,bl(4).Z,bl(4).z(1).w');
    hold on
    pcolor(s_7,bl(4).Z,bl(7).z(1).w');
    shading interp
    axis image
    caxis([cmin cmax]/1);

% $$$ figure
% $$$ colormap(jet)
% $$$ pcolor(s_4,bl(4).Z,bl(4).z(2).w');
% $$$ hold on
% $$$ pcolor(s_7,bl(4).Z,bl(7).z(2).w');
% $$$ shading interp
% $$$ axis image
% $$$ caxis([cmin cmax]/1);
% $$$ 
% $$$ figure
% $$$ colormap(jet)
% $$$ pcolor(s_4,bl(4).Z,bl(4).z(3).w');
% $$$ hold on
% $$$ pcolor(s_7,bl(4).Z,bl(7).z(3).w');
% $$$ shading interp
% $$$ axis image
% $$$ caxis([cmin cmax]/1);
% $$$ 
% $$$ figure
% $$$ colormap(jet)
% $$$ pcolor(s_4,bl(4).Z,bl(4).z(4).w');
% $$$ hold on
% $$$ pcolor(s_7,bl(4).Z,bl(7).z(4).w');
% $$$ shading flat
% $$$ axis image
% $$$ caxis([cmin cmax]/1);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%return

% $$$ figure
% $$$ pcolor(bl(7).r(nr).T)
% $$$ shading flat
% $$$ %caxis([cmin cmax]);
% $$$ caxis([0 400]);
% $$$ figure
% $$$ pcolor(bl(4).r(nr).T')
% $$$ shading flat
% $$$ %caxis([cmin cmax]);
% $$$ caxis([0 400]);

for nbl=1:nbloc;
    bl(nbl).Mis=sqrt(abs((bl(nbl).r(nr).p/p_ref).^((gam-1)/gam)-1.)*2/(gam-1));
end

Mis1=0.5*(mean(bl(1).Mis(1,:))+mean(bl(2).Mis(1,:)))
Mis2=0.5*(mean(bl(8).Mis(bl(8).nx,:))+mean(bl(9).Mis(bl(9).nx,:)))

P1=0.5*(mean(bl(1).r(nr).p(1,:))+mean(bl(2).r(nr).p(1,:)))/p_ref
P2=0.5*(mean(bl(8).r(nr).p(bl(8).nx,:))+mean(bl(9).r(nr).p(bl(9).nx,:)))/p_ref
P2_Mi1=(0.5*(gam+1))^(-gam/(gam-1))

% mean Mach

M1=0.5*(mean(bl(1).r(nr).M(1,:))+mean(bl(2).r(nr).M(1,:)))

U1=0.5*(mean(bl(1).r(nr).u(1,:))+mean(bl(2).r(nr).u(1,:)))
V1=0.5*(mean(bl(1).r(nr).v(1,:))+mean(bl(2).r(nr).v(1,:)))
atan(V1/U1)*180/pi

%return

% $$$ quiver(bl(3).X(bl(3).nx,1:10:end),bl(3).Y(bl(3).nx,1:10:end)+gap,bl(3).r(nr).u(bl(3).nx,1:10:end),bl(3).r(nr).v(bl(3).nx,1:10:end),'r-','linewidth',2)
% $$$ quiver(bl(4).X(1:10:end,1),bl(4).Y(1:10:end,1)+gap,bl(4).r(nr).u(1:10:end,1),bl(4).r(nr).v(1:10:end,1),'b','linewidth',2)
% $$$ quiver(bl(7).X(bl(7).nx,1:10:end),bl(7).Y(bl(7).nx,1:10:end)+gap,bl(7).r(nr).u(bl(7).nx,1:10:end),bl(7).r(nr).v(bl(7).nx,1:10:end),'m-','linewidth',2)
% $$$ quiver(bl(6).X(bl(6).nx,1:10:end),bl(6).Y(bl(6).nx,1:10:end),bl(6).r(nr).u(bl(6).nx,1:10:end),bl(6).r(nr).v(bl(6).nx,1:10:end),'k-','linewidth',2)
% $$$ 
% $$$ figure
% $$$ nd=1;
% $$$ nf=bl(3).ny;
% $$$ plot([nd:nf],bl(3).r(nr).u(bl(3).nx,:),'k');
% $$$ hold on
% $$$ nd=nf+1;
% $$$ nf=nd-1+bl(4).nx;
% $$$ plot([nd:nf],bl(4).r(nr).u(:,1),'r');
% $$$ nd=nf+1;
% $$$ nf=nd-1+bl(7).ny;
% $$$ plot([nd:nf],bl(7).r(nr).u(bl(7).nx,:),'b');
% $$$ nd=nf+1;
% $$$ nf=nd-1+bl(6).ny;
% $$$ plot([nd:nf],bl(6).r(nr).u(bl(6).nx,:),'g');

%return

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
    %bl(nbl).Mis=sqrt(abs((bl(nbl).P0/p_ref).^(-(gam-1)/gam)-1.)*2/(gam-1));
end

po1=0.5*(mean(bl(1).po(1,:))+mean(bl(2).po(1,:)))

po1=p_ref+0.5*16*3

for nbl=1:nbloc;
    bl(nbl).Mis=sqrt(abs((bl(nbl).P0/po1).^(-(gam-1)/gam)-1.)*2/(gam-1));
end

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
    %pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).po/(0.95*p_ref)); 
    pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).M0); 
    shading interp
    %shading flat
end
for nbl=1:nbloc;
    %pcolor(bl(nbl).X,bl(nbl).Y+gap,bl(nbl).po/(0.95*p_ref)); 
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
Mise=sqrt(abs((pe).^((gam-1)/gam)-1.)*2/(gam-1));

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
