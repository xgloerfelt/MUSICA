% =============================================
% Compute Ue and BL thicknesses
% =============================================

% Determination of BL edge
% ========================

yOm_th=3;

for i=2:nx
    yOmz(i,:)=bl(1).om3(i,:).*Y;
    yOmz(i,:)=-yOmz(i,:)/max(yOmz(i,:));
end

ich=1;
if ich==1
    figure
    nfig=nfig+1;
    plot(yOmz(10,:),'k')
    hold on
    plot(yOmz(50,:),'r')
    plot(yOmz(100,:),'b')
    plot(yOmz(200,:),'g')
    plot(yOmz(300,:),'m')
end

je=zeros(nx,1)+1;
for i=2:nx-1
    [me,je(i)]=max(yOmz(i,:));
end

if ich==1
    plot(je(10),yOmz(10,je(10)),'k*')
    plot(je(50),yOmz(50,je(50)),'r*')
    plot(je(100),yOmz(100,je(100)),'b*')
    plot(je(200),yOmz(200,je(200)),'g*')
    plot(je(300),yOmz(200,je(300)),'m*')
end

for i=2:nx-1
    while (yOmz(i,je(i))>yOm_th) && (je(i)<ny)
        je(i)=je(i)+1;
    end
    %U_e(i)=var_(i,je(i))
end

je(1:5)=je(6);
je(nx-4:nx)=je(nx-6);

if ich==1
    plot(je(10),yOmz(10,je(10)),'ko')
    plot(je(50),yOmz(50,je(50)),'ro')
    plot(je(100),yOmz(100,je(100)),'bo')
    plot(je(200),yOmz(200,je(200)),'go')
    plot(je(300),yOmz(200,je(300)),'mo')

    figure
    nfig=nfig+1;
    plot(je)
end

% Determination of edge quantities
% ================================
for i=1:nx
    Ue(i)=U0(i,je(i));
    Pe(i)=P0(i,je(i));
    RHOe(i)=RHO0(i,je(i));
    Te(i)=T0(i,je(i));
    mue(i)=mu0(i,je(i));
    Rem(i)=RHOe(i)*Ue(i)/mue(i);
end

if ich==1
    figure
    nfig=nfig+1;
    plot(X,Ue/U_ref)
end

% Store wall quantities
% =====================
for i=1:nx
    T_wall(i)=T0(i,1);
    rho_wall(i)=RHO0(i,1);
    mu_wall(i)=mu0(i,1);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Determination of thicknesses
% ============================

% epaisseur 99
% -------------
for i=1:nx
   j=1;
   while ((U0(i,j)<0.99*Ue(i)) & (j<ny))
        j=j+1;
   end
   delt(i)=Y(j);
   jmax(i)=j;
end

% displacement thickness
% ----------------------
deltaetoile=zeros(1,nx);
for i=1:nx
  for j=1:je(i)+1
    arg1 = 1-RHO0(i,j)*U0(i,j)/(Ue(i)*RHOe(i));
    arg2 = 1-RHO0(i,j+1)*U0(i,j+1)/(Ue(i)*RHOe(i));
    deltaetoile(i) = deltaetoile(i) + (arg1+arg2)/2.*(Y(j+1)-Y(j));
  end
end
for i=1:nx
    Retoile(i)=deltaetoile(i)*Rem(i);
    Retoile2(i)=deltaetoile(i)*U_ref*rho_ref/mu_ref;
end

% momentum thickness
% ------------------
deltatheta=zeros(1,nx);
for i=1:nx
  for j=1:je(i)
      arg1 = RHO0(i,j)*U0(i,j)/(RHOe(i)*Ue(i))*(1-U0(i,j)/Ue(i));
      arg2 = RHO0(i,j+1)*U0(i,j+1)/(RHOe(i)*Ue(i))*(1-U0(i,j+1)/Ue(i));
      deltatheta(i) = deltatheta(i) + (arg1+arg2)/2.*(Y(j+1)-Y(j));
      %arg1 = U0(i,j)/Ue(i)*(1-U0(i,j)/Ue(i));
      %arg2 = U0(i,j+1)/Ue(i)*(1-U0(i,j+1)/Ue(i));
      %deltatheta(i) = deltatheta(i) + (arg1+arg2)/2.*(Y(j+1)-Y(j));
  end
end
for i=1:nx
    Rtheta(i)=deltatheta(i)*Rem(i);
    Rdelta2(i)=deltatheta(i)*U_ref*rho_ref/mu_wall(i);
end

if iplot_delta==1

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
    %figure
    ouv_fig(nfig,16,7);
    nfig=nfig+1;
    axes('units','centimeters','position',[2. 2. 12. 5.]);
    plot(X/L,delt,'k-','linewidth',2)
    hold on
    plot(X/L,deltaetoile,'r-','linewidth',2)
    plot(X/L,deltatheta,'b-','linewidth',2)

    xlabel('$x/\delta_{in}','FontSize',13,'interpreter','latex')
    ylabel('$\delta$, $\delta^*$, $\delta_\theta$','FontSize',13,'interpreter','latex')
    set(gca,'FontSize',13);
    set(gca,'XLim',[0 X(nx)]/L)
    set(gca,'YLim',[0 6e-4])
    legend('$\delta$','$\delta^*$','$\delta_\theta$',...
           'fontsize',10,'interpreter','latex','Location','NorthWest')
    if iprint==1,print -depsc thicknesses.eps,end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
    ouv_fig(nfig,6,3);
    nfig=nfig+1;
    axes('units','centimeters','position',[1.7 1.5 8. 5.]);
    plot(X/L,deltaetoile*1e3,'b-','linewidth',2)
    hold on
    
    % Priebe & Martin 
    if Mach==7.2
        ipm=find(X/delta0*0.45>26,1','first');
        if ~isempty(ipm),plot(X(ipm)/L,2.48,'r*');end
    end
    
    xlabel('$x/\delta_{in}$','FontSize',12,'interpreter','latex')
    ylabel('$\delta^*$ (mm)','FontSize',12,'interpreter','latex')
    set(gca,'FontSize',12);
    set(gca,'XLim',[0 X(nx)]/L)
    %set(gca,'YLim',[0 36])
    if iprint==1,print -depsc deltas.eps,end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
    ouv_fig(nfig,6,3);
    nfig=nfig+1;
    axes('units','centimeters','position',[1.9 1.5 8. 5.]);
    plot(X/L,deltatheta*1e3,'b-','linewidth',2)
    hold on
    
    % Priebe & Martin 
    if Mach==7.2
        if ~isempty(ipm),plot(X(ipm)/L,0.175,'r*');end
    end
    
    xlabel('$x/\delta_{in}$','FontSize',12,'interpreter','latex')
    ylabel('$\delta_\theta$ (mm)','FontSize',12,'interpreter','latex')
    set(gca,'FontSize',12);
    set(gca,'XLim',[0 X(nx)]/L)
    %set(gca,'YLim',[0 2.3])
    if iprint==1,print -depsc theta.eps,end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
    ouv_fig(nfig,6,3);
    nfig=nfig+1;
    axes('units','centimeters','position',[1.5 1.5 8. 5.]);
    plot(Rtheta,deltaetoile./deltatheta,'b-','linewidth',2)
    hold on
    
    if Mach==7.2
        % Priebe & Martin 
        if ~isempty(ipm),plot(Rtheta(ipm),2.48/0.175,'r*');end
    elseif Mach==2
        % Wenzel 
        load([rep_scan 'Wenzel/H_M2.dat']);
        plot(H_M2(:,1),H_M2(:,2),'r','linewidth',1)
    end
    
    xlabel('$Re_\theta$','FontSize',12,'interpreter','latex')
    ylabel('$H$','FontSize',12,'interpreter','latex')
    set(gca,'FontSize',12);
    %set(gca,'XLim',[Rtheta(1) Rtheta(nx)])
    if Mach==7.2
        set(gca,'YLim',[13 17])
    elseif Mach==2
        set(gca,'YLim',[3.15 3.35])
    end
    if iprint==1,print -depsc H.eps,end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
    ouv_fig(nfig,6,3);
    nfig=nfig+1;
    axes('units','centimeters','position',[1.5 1.5 8. 5.]);
    plot(Rtheta,3*delt./deltaetoile,'b-','linewidth',2)
    hold on
    plot(Rtheta,delt./deltatheta,'b--','linewidth',2)
        
    xlabel('$Re_\theta$','FontSize',12,'interpreter','latex')
    ylabel('$H$','FontSize',12,'interpreter','latex')
    set(gca,'FontSize',12);
    %set(gca,'XLim',[Rtheta(1) Rtheta(nx)])
% $$$     if Mach==7.2
% $$$         set(gca,'YLim',[13 17])
% $$$     elseif Mach==2
% $$$         set(gca,'YLim',[3.15 3.35])
% $$$     end
    if iprint==1,print -depsc H.eps,end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%ù
    ouv_fig(nfig,6.5,3);
    nfig=nfig+1;
    axes('units','centimeters','position',[2. 1.5 8. 5.]);
    plot(X/L,Rtheta,'b-','linewidth',2)
    hold on
    
    % Priebe & Martin 
    if Mach==7.2
        if ~isempty(ipm),plot(X(ipm)/L,3300,'r*');end
    end
    
    plot(X/L,Rdelta2,'c--','linewidth',2)
    xlabel('$x/\delta_{in}$','FontSize',12,'interpreter','latex')
    ylabel('$Re_{\delta_2},\,Re_\theta$','FontSize',12,'interpreter','latex')
    set(gca,'FontSize',12);
    set(gca,'XLim',[0 X(nx)]/L)
    %set(gca,'YLim',[0 7000])
    if iprint==1,print -depsc Re_theta.eps,end

end
