% --------------------------------------
% Taylor-Green Vortex (TGV)
% --------------------------------------
close all; clear all;
igrid=1;

% ======================================================================
% Grid
% ======================================================================

% *****************
% Specify grid size
% *****************
N=64;

ngx=N;
ngy=N;
ngz=N;

L_ref=1.;
Lx=2.*pi*L_ref;   
Ly=2.*pi*L_ref;   
Lz=2.*pi*L_ref;   
deltax=Lx/ngx;
deltay=Ly/ngy;
deltaz=Lz/ngz;

% Cartesian grid
% --------------
for i=1:ngx
    xg(i)=(i-1)*deltax;
end
for j=1:ngy
    yg(j)=(j-1)*deltay;
end
for k=1:ngz
    zg(k)=(k-1)*deltaz;
end

% curvilinear grid
% ----------------
for i=1:ngx
    for j=1:ngy
        xgc(i,j)=xg(i);
        ygc(i,j)=yg(j);
        zgc(i,j)=0.;
    end
end

% Write plot3d file
% =================
nameGRID='tgv';

% write file
% ----------
fw=fopen([nameGRID '_mod_bl1.x'],'w');
fprintf(fw,'%8d\n',1);
fprintf(fw,'%8d %8d %8d\n',[ngx ngy 1]);
fprintf(fw,'%16.15e  ',xgc);
fprintf(fw,'\n','');
fprintf(fw,'%16.15e  ',ygc);
fprintf(fw,'\n','');
fprintf(fw,'%16.15e  ',zgc);

system('\cp tgv_mod_bl1.x Grid/');
