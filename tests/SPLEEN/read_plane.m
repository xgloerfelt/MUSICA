disp(['read plane']);

for nbl=1:nbloc

    f1= fopen([repp 'plane_001_bl' num2str(nbl) '.bin'],'r');
    frewind(f1);

    nrecord=4;
    nvar=9;

    var=zeros(bl(nbl).nx,bl(nbl).ny);
    
    % var: uu vv ww prs Tmp rho div Mach udf cfl_i cfl_j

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
            if m==9 ,bl(nbl).r(n).drhoj=var;end
       end    
    end

    fclose(f1);

end

if ixz==1
        
    disp(['read plane xz']);

    nrecord=4;
    nvar=5;

    for nbl=1:nbloc
        if nbl==4                
            f1= fopen([repp 'plane_00' num2str(npl) '_bl' num2str(nbl) '.bin'],'r');
            frewind(f1);
            var=zeros(bl(nbl).nx,bl(nbl).nz);
            for n=1:nrecord    
                for m=1:nvar
                    var = fread(f1,[bl(nbl).nx bl(nbl).nz],'double');
                    if m==1 ,bl(nbl).z(n).u=var;end
                    if m==2 ,bl(nbl).z(n).v=var;end
                    if m==3 ,bl(nbl).z(n).w=var;end
                    if m==4 ,bl(nbl).z(n).p=var;end
                    if m==5 ,bl(nbl).z(n).T=var;end
                end    
            end
            fclose(f1);
        end   
        if nbl==3 | nbl==6 | nbl==7                     
            f1= fopen([repp 'plane_00' num2str(npl) '_bl' num2str(nbl) '.bin'],'r');
            frewind(f1);
            var=zeros(bl(nbl).nx,bl(nbl).nz);
            for n=1:nrecord    
                for m=1:nvar
                    var = fread(f1,[bl(nbl).nx bl(nbl).nz],'double');
                    if m==1 ,bl(nbl).z(n).u=var;end
                    if m==2 ,bl(nbl).z(n).v=var;end
                    if m==3 ,bl(nbl).z(n).w=var;end
                    if m==4 ,bl(nbl).z(n).p=var;end
                    if m==5 ,bl(nbl).z(n).T=var;end
                end    
            end
            fclose(f1);
        end   
    end   
    
end
