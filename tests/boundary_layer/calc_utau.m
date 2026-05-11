% Calcul de utau et Cf
% ====================
% ordre 2 (decentre 0-4)
a04(1)=-25./12.;
a04(2)= 4.;
a04(3)=-3.;
a04(4)= 4./3.;
a04(5)=-1./4.;

for i=1:nx    
    j=1;dy4=0.;
    for l=0:4,dy4=dy4+a04(1+l)*Y(j+l);end    
    dudy=0;
    for l=0:4,dudy=dudy + a04(1+l)*U0(i,j+l);end        
    dudy=dudy/dy4;    
    
    % second-order
    %dudy=(U0(i,2)-U0(i,1))/(Y(2)-Y(1));

    tau_w(i)=mu_wall(i)*dudy;
    utau(i)=sqrt(tau_w(i)/rho_wall(i));
    Cf(i)=tau_w(i)/(0.5*rho_ref*U_ref^2);
    Cf2(i)=tau_w(i)/(0.5*RHOe(i)*Ue(i)^2);
end
disp('end calc utau')
