clear all, close all

rep='./';

% flow conditions
% ===============
read_info
% TO BE ADDED IN info.ini
isolver=2;
ngh=5;
L_scale=1e-3;

% read_param_blocks
% =================
% number of snapshot lines per block
for n=1:nbloc
    bl(n).nsn=1;
end
read_param_blocks_new

% read grid
% =========
for nbl=1:nbloc
    
    f1= fopen([rep 'grid_bl' num2str(nbl) '_ngh' num2str(ngh) '.bin'],'r');
    
    nxe=bl(nbl).nx+2*ngh;
    nye=bl(nbl).ny+2*ngh;
    nze=bl(nbl).nz+2*ngh;

    Xe= fread(f1,[nxe,nye],'double');
    Ye= fread(f1,[nxe,nye],'double');
    
    for i=1:bl(nbl).nx+2*ngh
        for j=1:bl(nbl).ny+2*ngh
            bl(nbl).X(i,j)=Xe(i,j);
            bl(nbl).Y(i,j)=Ye(i,j);
        end                
    end
    
    % Imin
    if bl(nbl).CL(1)<=0,bl(nbl).X(1:5,:)=NaN;end
    % Imax
    if bl(nbl).CL(2)<=0,bl(nbl).X(nxe-4:nxe,:)=NaN;end
    % Jmin
    if bl(nbl).CL(3)<=0,bl(nbl).X(:,1:5)=NaN;end
    % Jmax
    if bl(nbl).CL(4)<=0,bl(nbl).X(:,nye-4:nye)=NaN;end

end

figure
nbl=1;
p=pcolor(bl(nbl).X,bl(nbl).Y,bl(nbl).X+NaN);
set(p,'edgecolor','g')
hold on
p=pcolor(bl(nbl).X(6:bl(1).nx+5,6:bl(1).ny+5),bl(nbl).Y(6:bl(1).nx+5,6:bl(1).ny+5),...
         bl(nbl).X(6:bl(1).nx+5,6:bl(1).ny+5)+NaN);
set(p,'edgecolor','r')


axis image
