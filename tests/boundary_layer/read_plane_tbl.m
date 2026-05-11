disp(['read plane']);

nrecord=4;
nvar=4;

for nbl=1:nbloc

    f1= fopen([repp 'plane_001_bl' num2str(nbl) '.bin'],'r');
    frewind(f1);

    var=zeros(nx,ny);
    
    % var: rho prs uu vv ww mut k om
    
    for n=1:nrecord    
        for m=1:nvar
            var = fread(f1,[nx ny],'double');
            if m==1 ,r(n).rho=var;end
            if m==2 ,r(n).p=var;end
            if m==3 ,r(n).u=var;end
            if m==4 ,r(n).v=var;end
        end    
    end

    fclose(f1);

end
