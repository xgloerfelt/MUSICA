disp(['read stats']);

for nbl=1:nbloc

    f1= fopen([rep 'stats1_bl' num2str(nbl) '.bin'],'r');

    frewind(f1);

    bl(nbl).RHO0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).U0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).V0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).W0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).P0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).T0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    for kk=1:5
        dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    end
    bl(nbl).U2 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).V2 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).W2 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).UV = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    for kk=1:5
        dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    end
    bl(nbl).mum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');

    fclose(f1);

    f1= fopen([rep 'stats2_bl' num2str(nbl) '.bin'],'r');

    frewind(f1);

    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).c0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).M0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    
    nx=bl(nbl).nx;
    ny=bl(nbl).ny;
    for kk=1:26-5
        dum = fread(f1,[nx ny],'double');
    end 
    RHOT0 = fread(f1,[nx ny],'double');
    for kk=1:51
        dum = fread(f1,[nx ny],'double');
    end  
    RHOUU0 = fread(f1,[nx ny],'double');
    RHOVV0 = fread(f1,[nx ny],'double');
    RHOWW0 = fread(f1,[nx ny],'double');
    RHOTT0 = fread(f1,[nx ny],'double');
    for kk=1:3
        dum = fread(f1,[nx ny],'double');
    end  
    RHOUV0 = fread(f1,[nx ny],'double'); % 109
    for kk=1:45
        dum = fread(f1,[nx ny],'double');
    end  
    ldTx = fread(f1,[nx ny],'double'); % 155
    ldTy = fread(f1,[nx ny],'double'); % 156

    fclose(f1);

    if (is_curv==0)
        bl(nbl).RHO0 = bl(nbl).RHO0';
        bl(nbl).U0 = bl(nbl).U0';
        bl(nbl).V0 = bl(nbl).V0';
        bl(nbl).W0 = bl(nbl).W0';
        bl(nbl).P0 = bl(nbl).P0';
        bl(nbl).T0 = bl(nbl).T0';
        bl(nbl).c0 = bl(nbl).c0';
        bl(nbl).M0 = bl(nbl).M0';
        bl(nbl).U2 = bl(nbl).U2';
        bl(nbl).V2 = bl(nbl).V2';
        bl(nbl).W2 = bl(nbl).W2';
        bl(nbl).UV = bl(nbl).UV';
        bl(nbl).mum = bl(nbl).mum';
    end
    bl(nbl).uu=bl(nbl).U2-bl(nbl).U0.^2;
    bl(nbl).vv=bl(nbl).V2-bl(nbl).V0.^2;
    bl(nbl).ww=bl(nbl).W2-bl(nbl).W0.^2;
    bl(nbl).uv=bl(nbl).UV-bl(nbl).U0.*bl(nbl).V0;
    bl(nbl).urms=sqrt(bl(nbl).uu);
    bl(nbl).vrms=sqrt(bl(nbl).vv);
    bl(nbl).wrms=sqrt(bl(nbl).ww);
    
    clear dum

end
