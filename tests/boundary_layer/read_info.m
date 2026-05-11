%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% read info.ini
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fw = fopen([rep 'info.ini'],'r');

%nbloc & is_curv
fscanf(fw,'%c',19);
nbloc=fscanf(fw,'%d',1);
curv=fscanf(fw,'%s\n',1);
if curv=='T'
    is_curv=true;
elseif curv=='F'
    is_curv=false;
end
%NX NY NZ
for n=1:nbloc
    fscanf(fw,'%c',19);
    bl(n).nx=fscanf(fw,'%d',1);
    bl(n).ny=fscanf(fw,'%d',1);
    bl(n).nz=fscanf(fw,'%d\n',1);
end
%Etot0 mgtot0
fscanf(fw,'%c',19);
Etot0=fscanf(fw,'%e',1);
mgtot0=fscanf(fw,'%e\n',1);
%xmin ymin zmin
fscanf(fw,'%c',19);
xmin=fscanf(fw,'%e',1);
ymin=fscanf(fw,'%e',1);
zmin=fscanf(fw,'%e\n',1);
%xmax ymax zmax
fscanf(fw,'%c',19);
xmax=fscanf(fw,'%e',1);
ymax=fscanf(fw,'%e',1);
zmax=fscanf(fw,'%e\n',1);
%Mref Reref
fscanf(fw,'%c',19);
Mach=fscanf(fw,'%e',1);
Re_ref=fscanf(fw,'%e\n',1);
%Mupref Muref;
fscanf(fw,'%c',19);
muw_ref=fscanf(fw,'%e',1);
mu_ref=fscanf(fw,'%e\n',1);
%Roref Pref Tref
fscanf(fw,'%c',19);
rho_ref=fscanf(fw,'%e',1);
p_ref=fscanf(fw,'%e',1);
T_ref=fscanf(fw,'%e\n',1);
%Uref cref Tscale
fscanf(fw,'%c',19);
U_ref=fscanf(fw,'%e',1);
c_ref=fscanf(fw,'%e',1);
tscale=fscanf(fw,'%e\n',1);
%L_ref Lgrid ngh
fscanf(fw,'%c',19);
L_ref=fscanf(fw,'%e',1);
L_scale=fscanf(fw,'%e',1);
ngh=fscanf(fw,'%d\n',1);
fscanf(fw,'%c',19);
dt=fscanf(fw,'%e\n',1);

%return
fscanf(fw,'%c',19);
delta0=fscanf(fw,'%e',1);
utau0=fscanf(fw,'%e\n',1);
