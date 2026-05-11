disp(['  read stats']);

for nbl=1:nbloc

    f1= fopen([rep 'stats1_bl' num2str(nbl) '.bin'],'r');
    frewind(f1);

  RHO0 = fread(f1,[nx ny],'double');
    U0 = fread(f1,[nx ny],'double');
    V0 = fread(f1,[nx ny],'double');
    W0 = fread(f1,[nx ny],'double');
    P0 = fread(f1,[nx ny],'double');
    T0 = fread(f1,[nx ny],'double');
    RHOU0 = fread(f1,[nx ny],'double');
    RHOV0 = fread(f1,[nx ny],'double');
    RHOW0 = fread(f1,[nx ny],'double');
    for kk=1:2
        dum = fread(f1,[nx ny],'double');
    end
    U2 = fread(f1,[nx ny],'double');
    V2 = fread(f1,[nx ny],'double');
    W2 = fread(f1,[nx ny],'double');
    UV = fread(f1,[nx ny],'double');
    for kk=1:3
        dum = fread(f1,[nx ny],'double');
    end
    P2 = fread(f1,[nx ny],'double');
    T2 = fread(f1,[nx ny],'double');
    mu0 = fread(f1,[nx ny],'double');

    fclose(f1);
   
% $$$     if (is_curv==0)
% $$$         RHO0 = RHO0';
% $$$         U0 = U0';
% $$$         V0 = V0';
% $$$         W0 = W0';
% $$$         RHOU0 = RHOU0';
% $$$         RHOV0 = RHOV0';
% $$$         RHOW0 = RHOW0';
% $$$         P0 = P0';
% $$$         T0 = T0';
% $$$         U2 = U2';
% $$$         V2 = V2';
% $$$         W2 = W2';
% $$$         UV = UV';
% $$$         P2 = P2';
% $$$         T2 = T2';
% $$$         mu0 = mu0';
% $$$     end
    
% $$$     U0f=RHOU0./RHO0;
% $$$     V0f=RHOV0./RHO0;
% $$$     W0f=RHOW0./RHO0;
    uu=abs(U2-U0.^2);
    vv=abs(V2-V0.^2);
    ww=abs(W2-W0.^2);
    pp=abs(P2-P0.^2);
    uv=UV-U0.*V0;
    urms=sqrt(uu);
    vrms=sqrt(vv);
    wrms=sqrt(ww);    
    prms=sqrt(pp);    
        
    f1= fopen([rep 'stats2_bl' num2str(nbl) '.bin'],'r');

    frewind(f1);

    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).c0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).M0 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    for kk=1:18
        dum = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    end
    % vorticity
    bl(nbl).om1 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).om2 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    bl(nbl).om3 = fread(f1,[bl(nbl).nx bl(nbl).ny],'double');
    %%%bl(nbl).om=sqrt(bl(nbl).om1.^2+bl(nbl).om2.^2+bl(nbl).om3.^2);
    
    fclose(f1);
    
% $$$     f1= fopen([rep 'stats2_bl' num2str(nbl) '.bin'],'r');
% $$$     frewind(f1);
% $$$ 
% $$$     for kk=1:26
% $$$         dum = fread(f1,[nx ny],'double');
% $$$     end 
% $$$     RHOT0 = fread(f1,[nx ny],'double');
% $$$     for kk=1:51
% $$$         dum = fread(f1,[nx ny],'double');
% $$$     end  
% $$$     RHOUU0 = fread(f1,[nx ny],'double');
% $$$     RHOVV0 = fread(f1,[nx ny],'double');
% $$$     RHOWW0 = fread(f1,[nx ny],'double');
% $$$     RHOTT0 = fread(f1,[nx ny],'double');
% $$$     for kk=1:3
% $$$         dum = fread(f1,[nx ny],'double');
% $$$     end  
% $$$     RHOUV0 = fread(f1,[nx ny],'double');
% $$$ 
% $$$     if (is_curv==0)
% $$$         RHOT0 = RHOT0';
% $$$         RHOUU0 = RHOUU0';
% $$$         RHOVV0 = RHOVV0';
% $$$         RHOWW0 = RHOWW0';
% $$$         RHOUV0 = RHOUV0';
% $$$     end
% $$$     uuf=RHOUU0./RHO0-U0f.^2;
% $$$     vvf=RHOVV0./RHO0-V0f.^2;
% $$$     wwf=RHOWW0./RHO0-W0f.^2;
% $$$     uvf=RHOUV0./RHO0-U0f.*V0f;
% $$$     urmsf=sqrt(abs(uuf));
% $$$     vrmsf=sqrt(abs(vvf));
% $$$     wrmsf=sqrt(abs(wwf));    

% $$$     for kk=1:10
% $$$         dum = fread(f1,[nx ny],'double');
% $$$     end   
% $$$     Pr = fread(f1,[nx ny],'double');
% $$$     Eck = fread(f1,[nx ny],'double');
% $$$     rdudx = fread(f1,[nx ny],'double');
% $$$     rdudy = fread(f1,[nx ny],'double');
% $$$     dum = fread(f1,[nx ny],'double');
% $$$     rdvdx = fread(f1,[nx ny],'double');
% $$$     rdvdy = fread(f1,[nx ny],'double');
% $$$     for kk=1:8
% $$$         dum = fread(f1,[nx ny],'double');
% $$$     end   
% $$$     vort0 = fread(f1,[nx ny],'double');
% $$$     for kk=1:27
% $$$         dum = fread(f1,[nx ny],'double');
% $$$     end   
% $$$     DRx0 = fread(f1,[nx ny],'double');
% $$$     DRy0 = fread(f1,[nx ny],'double');
% $$$     DRx2 = fread(f1,[nx ny],'double');
% $$$     DRy2 = fread(f1,[nx ny],'double');
% $$$     for kk=1:28
% $$$         dum = fread(f1,[nx ny],'double');
% $$$     end   
% $$$     Frhou = fread(f1,[nx ny],'double');
% $$$     Frhov = fread(f1,[nx ny],'double');
% $$$     Frhow = fread(f1,[nx ny],'double');
% $$$     Grhov = fread(f1,[nx ny],'double');
% $$$     Grhow = fread(f1,[nx ny],'double');
% $$$     Hrhow = fread(f1,[nx ny],'double');
% $$$     
% $$$     DRxrms=DRx2-DRx0.^2;
% $$$     DRyrms=DRy2-DRy0.^2;
% $$$     DRxrms=sqrt(DRxrms);
% $$$     DRyrms=sqrt(DRyrms);
% $$$     
% $$$     fclose(f1);
    
    clear dum

end
