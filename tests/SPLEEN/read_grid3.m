% ====================================
% Read extended grid written in MPI-IO
% ====================================

if isolver==1|2

    if isolver==1,disp(['  read grid cartesian']);end
    if isolver==2,disp(['  read grid curv 2.5D']);end

    for nbl=1:nbloc
        
        f1= fopen([rep 'grid_bl' num2str(nbl) '_ngh' num2str(ngh) '.bin'],'r');
        
        nxe=bl(nbl).nx+2*ngh;
        nye=bl(nbl).ny+2*ngh;
        nze=bl(nbl).nz+2*ngh;

        if isolver==1
            
            Xe= fread(f1,nxe,'double');
            for i=1:bl(nbl).nx
                bl(nbl).X(i)=Xe(i+ngh);
            end                
            
            Ye= fread(f1,nye,'double');
            for j=1:bl(nbl).ny
                bl(nbl).Y(j)=Ye(j+ngh);
            end 
            
        elseif isolver==2
            
            Xe= fread(f1,[nxe,nye],'double');
            Ye= fread(f1,[nxe,nye],'double');
            
            for i=1:bl(nbl).nx
                for j=1:bl(nbl).ny
                    bl(nbl).X(i,j)=Xe(i+ngh,j+ngh);
                    bl(nbl).Y(i,j)=Ye(i+ngh,j+ngh);
                end                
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
    
elseif isolver==3
    
    if iread3d==1

        disp(['  read grid full 3D curv']);

        for nbl=1:nbloc

            if is_fine==1
                f1= fopen([repg 'ls59_ngh5_mod_bl' num2str(nbl) '.bin'],'r');
            else
                f1= fopen([repg 'ls59c_ngh5_mod_bl' num2str(nbl) '.bin'],'r');
            end
            
            nxe=bl(nbl).nx+2*ngh;
            nye=bl(nbl).ny+2*ngh;
            nze=bl(nbl).nz+2*ngh;

            Xe= fread(f1,[nxe*nye*nze],'double');
            Xe=reshape(Xe,nxe,nye,nze);
            
            Ye= fread(f1,[nxe*nye*nze],'double');
            Ye=reshape(Ye,nxe,nye,nze);
            
            Ze= fread(f1,[nxe*nye*nze],'double');
            Ze=reshape(Ze,nxe,nye,nze);

            for i=1:bl(nbl).nx
                for j=1:bl(nbl).ny
                    bl(nbl).X(i,j)=mean(Xe(i+ngh,j+ngh,:));
                    bl(nbl).Y(i,j)=mean(Ye(i+ngh,j+ngh,:));
                    %bl(nbl).X(i,j)=Xe(i+ngh,j+ngh,300+ngh);
                    %bl(nbl).Y(i,j)=Ye(i+ngh,j+ngh,300+ngh);
                end                
            end                
            for k=1:bl(nbl).nz
                bl(nbl).Z(k)=Ze(6,6,k+ngh);
            end

            clear Xe Ye Ze
            
            filename=[rep 'grid_bl' num2str(nbl) '.mat'];
            
            Xe=bl(nbl).X;
            Ye=bl(nbl).Y;
            Ze=bl(nbl).Z;
            save(filename,'Xe','Ye','Ze')
            
            clear Xe Ye Ze
        end 

    else
        
        disp(['read grid.mat']);

        for nbl=1:nbloc
            filename=[rep 'grid_bl' num2str(nbl) '.mat'];
            load(filename);
            bl(nbl).X=Xe;
            bl(nbl).Y=Ye;
            bl(nbl).Z=Ze;
            clear Xe Ye Ze
        end 
        
    end 

end 
   
% rescale
% =======
for nbl=1:nbloc    
    bl(nbl).X=bl(nbl).X*L_scale;
    bl(nbl).Y=bl(nbl).Y*L_scale;
    bl(nbl).Z=bl(nbl).Z*L_scale;
end
