% -----------------------------------------
% Benchmark case: TGV (Taylor-Green Vortex) 
% -----------------------------------------
close all; clear all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameters
% ==========
rep='./';
read_info
gam=1.4;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Read solution
% =============
rep='./';
%rep='NEW_cart/';

% cas 1: pressure
% cas 2: velocity u
% cas 3: velocity v
% cas 4: velocity w
% cas 5: density
% cas 6: vorticity
cas=2;
read_bin_block_c

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if is_curv==0
   Uxy=bl(1).Uxy';
else
   Uxy=bl(1).Uxy;
end

if cas==1
    Uxy=Uxy-p_ref;
    cmin=-1;
    cmax= 1;
elseif cas==2|cas==3|cas==4
    cmin=-5;
    cmax= 5;
elseif cas==6
    cmin=-50*1;
    cmax= 50*1;
end

% case TGV (only 1 block)
X=bl(1).X;
Y=bl(1).Y;
Z=bl(1).Z;

figure
colormap(jet)
pcolor(X,Y,Uxy);
shading interp;
caxis([cmin cmax]);
axis image

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

load([rep 'stats.dat'])
t=stats(:,1);
k=stats(:,2);

deltat=t(2)-t(1)
nn=length(t);
dkdt=zeros(nn,1);
for n=2:nn-1
dkdt(n)=0.5*(k(n+1)-k(n-1))/deltat;
end
dkdt(1)=(k(2)-k(1))/deltat;
dkdt(nn)=(k(nn)-k(nn-1))/deltat;

%load(['OLD/stats.dat'])
load(['stats1.dat'])
to=stats1(:,1);
ko=stats1(:,2);

deltat=to(2)-to(1)
nn=length(to);
dkdto=zeros(nn,1);
for n=2:nn-1
dkdto(n)=0.5*(ko(n+1)-ko(n-1))/deltat;
end
dkdto(1)=(ko(2)-ko(1))/deltat;
dkdto(nn)=(ko(nn)-ko(nn-1))/deltat;


load(['NEW_cart/stats.dat'])
tn=stats(:,1);
kn=stats(:,2);

deltat=tn(2)-tn(1)
nn=length(tn);
dkdtn=zeros(nn,1);
for n=2:nn-1
dkdtn(n)=0.5*(kn(n+1)-kn(n-1))/deltat;
end
dkdtn(1)=(kn(2)-kn(1))/deltat;
dkdtn(nn)=(kn(nn)-kn(nn-1))/deltat;

figure
plot(t,k,'k','linewidth',2)
hold on
plot(to,ko,'m--')
plot(tn,kn,'g--')
set(gca,'XLim',[0 15])

figure
plot(t,-dkdt,'k','linewidth',2)
hold on
plot(to,-dkdto,'m--')
plot(tn,-dkdtn,'g--')

load dns_re1600H.dat
plot(dns_re1600H(:,1),dns_re1600H(:,2),'ro')

set(gca,'XLim',[0 15])
set(gca,'YLim',[0 0.015])
