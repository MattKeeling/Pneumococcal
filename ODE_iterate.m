function [T, y, y07]=ODE_iterate(ns,na,nv,nr,M, N, mu, C, Gamma,Z, omega, Omega, rho, V_uptake_old, beta, betaCOVID, Eps, tspan, y0, Project)
   % burn-in
   % No vaccination
   v = zeros(na,ns);
   [t,y1] = ode45(@(t,y) TheODEs(t,y,ns,na,nv,nr,M, N, mu, C, Gamma,Z, omega, Omega, rho, beta, v, 1, Eps), tspan, y0);
   y1=Normalisey(y1,N);
   y07=abs(y1(end,:)); % just to weed out any negative values.
   
   %run for 6 years without vaccination and then another few months
   %January 2000 to September 2006
   tspan=[0:348]; 
   [t,y1] = ode45(@(t,y) TheODEs(t,y,ns,na,nv,nr,M, N, mu, C, Gamma,Z, omega, Omega, rho, beta, v, 1, Eps), tspan, y07');
   y1=Normalisey(y1,N);
   y=y1;
   
   if length(V_uptake_old)==1
       V_uptake_old=[V_uptake_old 0];
   end
   
   t0=0; V=zeros(sum(Project(:,1)),1);
   for p=1:size(Project,1)
       V(t0+[1:Project(p,1)])=Project(p,2); t0=t0+Project(p,1);
   end
   V(191+517+[1:61])=V(191+517+[1:61])-100; % COVID TIMES !
   V(191+517+300:end)=V(191+517+300:end)+100; % ADD IN VACCINATION OF ELDERLY.
       
   t0=1; PCV7=[4 7 12 16 19 21 24]; PCV13=[1 3 4 5 6 7 9 12 16 19 20 21 24];
   PCV15=[1 3 4 5 6 7 9 12 16 19 20 21 23 24 25];
   PCV20=[1 3 4 5 6 7 9 10 12 13 14 15 16 17 19 20 21 23 24 25];
   PCV21=[3 6 9 20 23 25 10 13 14 15 17 11 18]; % plus 15A, 15C, 16F, 20A, 23A, 23B, 24F, 31, 35B
   v1=0.94; v2=0.93;
   while t0<length(V)
       Vtype=V(t0); VT=Vtype;
       MM=length(V)-t0;
       m=find(V(t0:end)~=Vtype,1); 
       if ~isempty(m), MM=m;  end
       
       v=zeros(na,ns); 
       
       t0=t0+MM(1); 
       if t0>(52*4) v2=0.91; end
       %if t0>(52*24) v2=0.85; end
       if Vtype<0 Vtype=Vtype+100;end  
       if Vtype>=100 Vtype=Vtype-100;  v(7,PCV20)=V_uptake_old(1); v(8,PCV20)=V_uptake_old(2); end  % Vaccination with PCV20 at age 65 and/or 75 depending on uptake.
       if Vtype==1 || Vtype==7 v(1,PCV7)=v1; v(2,PCV7)=v2; Vtype=1; end
       if Vtype==2 || Vtype==13 v(1,PCV13)=v1; v(2,PCV13)=v2; Vtype=2;  end
       if Vtype==3 || Vtype==20 v(1,PCV20)=v1; v(2,PCV20)=v2; Vtype=3;  end
       if Vtype==4 || Vtype==15 v(1,PCV15)=v1; v(2,PCV15)=v2; Vtype=3;  end
       if Vtype==0 Vtype=1; end
             
       
       tspan=[0:MM(1)];
       
       if VT<0 % COVID
           [t,y2] = ode45(@(t,y) TheODEs(t,y,ns,na,nv,nr,M, N, mu, C, Gamma,Z, omega, Omega, rho, beta*betaCOVID, v, Vtype, Eps), tspan, y(end,:)');
       else
           [t,y2] = ode45(@(t,y) TheODEs(t,y,ns,na,nv,nr,M, N, mu, C, Gamma,Z, omega, Omega, rho, beta, v, Vtype, Eps), tspan, y(end,:)');
       end
       y2=Normalisey(y2,N);
   
       y=[y; y2];
       
   end
   T=[1:size(y,1)];
end

function [y]=Normalisey(y,N)
for a=1:9, for i=1:26
        k=(9*(i-1)+a):(9*26):size(y,2);
        y(:,k)=y(:,k)*N(a)./(sum(y(:,k),2)*ones(1,length(k)));
    end, end
end