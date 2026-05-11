precision = 'double';
%%precision = 'float';
% Att.--> double precision
% Att.--> IEEE fortran binary file in Big Endian format

for nbl=1:nbloc
%for nbl=1:1

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Read extended grid written in MPI-IO
% ====================================
for nbl=1:nbloc
    
    f1= fopen([rep 'grid_bl' num2str(nbl) '_ngh' num2str(ngh) '.bin'],'r');
    
    nxe=bl(nbl).nx+2*ngh;
    nye=bl(nbl).ny+2*ngh;
    nze=bl(nbl).nz+2*ngh;

    Xe= fread(f1,[nxe,nye],'double');
    Ye= fread(f1,[nxe,nye],'double');
    
    for i=1:bl(nbl).nx
        for j=1:bl(nbl).ny
            bl(nbl).X(i,j)=Xe(i+ngh,j+ngh);
            bl(nbl).Y(i,j)=Ye(i+ngh,j+ngh);
        end                
    end
    
    if bl(nbl).nz==1
        bl(nbl).Z=0;
    else
        Ze= fread(f1,nze,'double');
        for k=1:bl(nbl).nz
            bl(nbl).Z(k)=Ze(k+ngh);
        end
    end
    
    clear Xe Ye Ze
    
end % LOOP blocks 
   
% rescale
% =======
for nbl=1:nbloc    
    bl(nbl).X=bl(nbl).X*L_scale;
    bl(nbl).Y=bl(nbl).Y*L_scale;
    bl(nbl).Z=bl(nbl).Z*L_scale;
end

% non-dimensionalize
% ==================
for nbl=1:nbloc;
    bl(nbl).X=bl(nbl).X/L_ref;
    bl(nbl).Y=bl(nbl).Y/L_ref;
    bl(nbl).Z=bl(nbl).Z/L_ref;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
bl(nbl).U1 = zeros(bl(nbl).nx,bl(nbl).ny);
bl(nbl).U2 = zeros(bl(nbl).nx,bl(nbl).ny);
bl(nbl).U3 = zeros(bl(nbl).nx,bl(nbl).ny);
bl(nbl).U4 = zeros(bl(nbl).nx,bl(nbl).ny);

disp(['  reading restart_bl' num2str(nbl) '.bin ..']);

f1= fopen([rep 'restart_bl' num2str(nbl) '.bin'],'r');
%f1= fopen([rep 'restart0000_0000_bl' num2str(nbl) '.bin'],'r');
frewind(f1);

Pp = zeros(bl(nbl).nx,bl(nbl).ny);

% $$$ ro = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
% $$$ rou= fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
% $$$ rov= fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
% $$$ row= fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
% $$$ roe= fread(f1,[bl(nbl).nx bl(nbl).ny],'double');

ro = fread(f1,[bl(nbl).nx*bl(nbl).ny*bl(nbl).nz],'double');
rou= fread(f1,[bl(nbl).nx*bl(nbl).ny*bl(nbl).nz],'double');
rov= fread(f1,[bl(nbl).nx*bl(nbl).ny*bl(nbl).nz],'double');
row= fread(f1,[bl(nbl).nx*bl(nbl).ny*bl(nbl).nz],'double');
roe= fread(f1,[bl(nbl).nx*bl(nbl).ny*bl(nbl).nz],'double');
ro = reshape(ro ,bl(nbl).nx,bl(nbl).ny,bl(nbl).nz);
rou= reshape(rou,bl(nbl).nx,bl(nbl).ny,bl(nbl).nz);
rov= reshape(rov,bl(nbl).nx,bl(nbl).ny,bl(nbl).nz);
row= reshape(row,bl(nbl).nx,bl(nbl).ny,bl(nbl).nz);
roe= reshape(roe,bl(nbl).nx,bl(nbl).ny,bl(nbl).nz);

fclose(f1);

k=10;
if (bl(1).nz==1) k=1;end
    
if cas==1,Pp=(gam-1.)*(roe(:,:,k)-0.5*(rou(:,:,k).^2+rov(:,:,k).^2+row(:,:,k).^2)./ro(:,:,k));end
if cas==2|cas==6,Up=rou(:,:,k)./ro(:,:,k);end
if cas==3|cas==6,Vp=rov(:,:,k)./ro(:,:,k);end
if cas==4,Wp=row(:,:,k)./ro(:,:,k);end

if cas==1,bl(nbl).Uxy=Pp;end
if cas==2,bl(nbl).Uxy=Up;end
if cas==3,bl(nbl).Uxy=Vp;end
if cas==4,bl(nbl).Uxy=Wp;end
if cas==6,
    if is_curv==1
        for i=1:bl(nbl).nx
            j=1;
            bl(nbl).dUpdy(i,j)=(Up(i,j+1)-Up(i,j))/(bl(nbl).Y(i,j+1)-bl(nbl).Y(i,j));
            for j=2:bl(nbl).ny-1
                bl(nbl).dUpdy(i,j)=(Up(i,j+1)-Up(i,j-1))/(bl(nbl).Y(i,j+1)-bl(nbl).Y(i,j-1));
            end
            j=bl(nbl).ny;
            bl(nbl).dUpdy(i,j)=(Up(i,j)-Up(i,j-1))/(bl(nbl).Y(i,j)-bl(nbl).Y(i,j-1));
        end
        for j=1:bl(nbl).ny
            i=1;
            bl(nbl).dVpdx(i,j)=(Vp(i+1,j)-Vp(i,j))/(bl(nbl).X(i+1,j)-bl(nbl).X(i,j));
            for i=2:bl(nbl).nx-1
                bl(nbl).dVpdx(i,j)=(Vp(i+1,j)-Vp(i-1,j))/(bl(nbl).X(i+1,j)-bl(nbl).X(i-1,j));
            end
            i=bl(nbl).nx;
            bl(nbl).dVpdx(i,j)=(Vp(i,j)-Vp(i-1,j))/(bl(nbl).X(i,j)-bl(nbl).X(i-1,j));
        end
        bl(nbl).Uxy=bl(nbl).dVpdx-bl(nbl).dUpdy;
    elseif is_curv==0
        for i=1:bl(nbl).nx
            j=1;
            bl(nbl).dUpdy(i,j)=(Up(i,j+1)-Up(i,j))/(bl(nbl).Y(j+1)-bl(nbl).Y(j));
            for j=2:bl(nbl).ny-1
                bl(nbl).dUpdy(i,j)=(Up(i,j+1)-Up(i,j-1))/(bl(nbl).Y(j+1)-bl(nbl).Y(j-1));
            end
            j=bl(nbl).ny;
            bl(nbl).dUpdy(i,j)=(Up(i,j)-Up(i,j-1))/(bl(nbl).Y(j)-bl(nbl).Y(j-1));
        end
        for j=1:bl(nbl).ny
            i=1;
            bl(nbl).dVpdx(i,j)=(Vp(i+1,j)-Vp(i,j))/(bl(nbl).X(i+1)-bl(nbl).X(i));
            for i=2:bl(nbl).nx-1
                bl(nbl).dVpdx(i,j)=(Vp(i+1,j)-Vp(i-1,j))/(bl(nbl).X(i+1)-bl(nbl).X(i-1));
            end
            i=bl(nbl).nx;
            bl(nbl).dVpdx(i,j)=(Vp(i,j)-Vp(i-1,j))/(bl(nbl).X(i)-bl(nbl).X(i-1));
        end
        bl(nbl).Uxy=bl(nbl).dVpdx-bl(nbl).dUpdy;
    end
end

if (bl(1).nz~=1)

j=10;
if cas==1,Pp=(gam-1.)*(roe(:,j,:)-0.5*(rou(:,j,:).^2+rov(:,j,:).^2+row(:,j,:).^2)./ro(:,j,:));end
if cas==2|cas==6,Up=rou(:,j,:)./ro(:,j,:);end
if cas==3|cas==6,Vp=rov(:,j,:)./ro(:,j,:);end
if cas==4,Wp=row(:,j,:)./ro(:,j,:);end

if cas==1,bl(nbl).Uxz=Pp;end
if cas==2,bl(nbl).Uxz=Up;end
if cas==3,bl(nbl).Uxz=Vp;end
if cas==4,bl(nbl).Uxz=Wp;end

end

% $$$ for n=1:4
% $$$     
% $$$     if n==1,timestamp='0016_6666';end
% $$$     if n==2,timestamp='0033_3333';end
% $$$     if n==3,timestamp='0049_9999';end
% $$$     if n==4,timestamp='0066_6666';end
% $$$     
% $$$     disp(['read plane ' timestamp]);
% $$$ 
% $$$     f1= fopen([rep 'plane_001_sol_' timestamp '.bin'],'r');
% $$$     frewind(f1);
% $$$ 
% $$$     dummy = zeros(nx,ny);
% $$$     Pp = zeros(nx,ny);
% $$$ 
% $$$     dummy  = fread(f1,[nx ny],'double');
% $$$     dummy  = fread(f1,[nx ny],'double');
% $$$     Pp  = fread(f1,[nx ny],'double');
% $$$     if n==1,U1=Pp;end
% $$$     if n==2,U2=Pp;end
% $$$     if n==3,U3=Pp;end
% $$$     if n==4,U4=Pp;end
% $$$     dummy  = fread(f1,[nx ny],'double');
% $$$     dummy  = fread(f1,[nx ny],'double');
% $$$     dummy  = fread(f1,[nx ny],'double');
% $$$ 
% $$$     fclose(f1);
% $$$ 
% $$$ end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% $$$ bl(nbl).U1 = bl(nbl).U1';
% $$$ bl(nbl).U2 = bl(nbl).U2';
% $$$ bl(nbl).U3 = bl(nbl).U3';
% $$$ bl(nbl).U4 = bl(nbl).U4';

end
