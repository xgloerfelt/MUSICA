% ====================================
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

% create background grid
% ======================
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

% blade coordinate
% ================
Xb=[bl(3).X(:,1);bl(4).X(:,1);bl(7).X(:,1);bl(6).X(:,1)];
Yb=[bl(3).Y(:,1);bl(4).Y(:,1);bl(7).Y(:,1);bl(6).Y(:,1)-gap];
