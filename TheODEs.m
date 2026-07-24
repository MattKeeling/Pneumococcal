% Definig the ode system
function dydt = TheODEs(t,y,ns,na,nv,nr,M, N, mu,C, gamma, Z, omega, Omega, rho, beta, v, VaccType, Eps)

% Impact of one dose (relative to two)
OneDoseEffect=0.7;
% Don't wane vaccine in 2nd age-class
Omega(1:2,:)=0;  

%Setting numerical values needed to match eqs in the iterations
xs = -na;
xv = na*(ns-nv)-nv;
xi = na*(ns+ns*nv-1);
xr = na*(ns*nv+2*ns-nr)-nr;
%Z = zeros(26,26);

%Birth rate, only in first age group
B = [0.01024941 *sum(N)/52,0,0,0,0,0,0,0,0];

%Parameters
lambda = zeros(na,ns); % initiating the force of infection matrix
NotInf=zeros(na,ns); CIN=zeros(na,ns); ZgI=zeros(na,ns); ZgISN=zeros(na,ns); Vhat=zeros(na,ns);

% Define useful terms, everything as matrices
NN=na*ns;
S = reshape(y(1:NN),na,ns);
I = reshape(y(NN+[1:(4*NN)]),na,ns,4);    % I no vacc, I from PCV7, 13 & 20.
R = reshape(y(NN*5+[1:(nr*NN)]),na,ns,nr);
V = reshape(y(NN*(5+nr)+[1:(3*nv*NN)]),na,ns,3*nv); % four vaccines PCV7, PCV13 and PCV20.

dS=zeros(na,ns);
dI=zeros(na,ns,4);
dR=zeros(na,ns,nr);
dV=zeros(na,ns,nv*3);
dydt = zeros(ns*na*(5+3*nv+nr),1); % initializing dydt with total appropriate dimension

% Values of infection to use in ODEs
Iapprox=sum(I,3);

% Running the for loop over strain i (1:ns), age a (1:na)

% Need to have reduced protection in age-group 2, who have only had one
% dose. Easier to do this if we have 1-rho defined
OneMinusRho=zeros(na,ns,3);
for a=na:-1:1, OneMinusRho(a,:,:)=1-rho(1:ns,1:3); end
if size(rho,1)>ns
    OneMinusRho(na,:,:)=ones(26,1)*(1-rho(ns+1,1:3)); OneMinusRho(na-1,:,:)=ones(26,1)*(1-rho(ns+1,1:3));  % Set the efficacy for older ages.
else
    OneMinusRho(na,:,:)=0.5; OneMinusRho(na-1,:,:)=0.5;
end
OneMinusRho(na,3,:)=1-0.9;  OneMinusRho(na-1,3,:)=1-0.9;
ProtectiveEffect=ones(na,1); 
ProtectiveEffect(1)=0; 
ProtectiveEffect(2)=OneDoseEffect; % only after first dose

for i=1:ns
    for a=1:na
        lambda(a,i) = beta(i)*M(a,:)*(Iapprox(:,i)./N) + Eps;
        NotInf(a,i) = 1 + Iapprox(a,i)/N(a) - sum(Iapprox(a,:)/N(a));  % [1 - sum_{j \n i} I_{a,j} / N_a
        CIN(a,i) = C(i,:)*Iapprox(a,:)'/N(a); % sum_{j \ne i} C_{i,j} I_{a,j} / N_a
        for VT=1:3
           Vhat(a,i)=Vhat(a,i) + sum(V(a,i,VT*nv+[1:nv]-nv))*(1-ProtectiveEffect(a)*OneMinusRho(a,i,VT));
        end
    end
end


for i=ns:-1:1
    for a=na:-1:1
        ZgI(a,i) = (Z(i,:).*Iapprox(a,:))*gamma(a,:)';   %sum_k \ ne i} Z_{i,k} \gamma_{a,k} I_{a,k}  Don't need to worry about k \ne i as Z_{i,i}=0.
        ZgISN(a,i) = ((Z(i,:).*Iapprox(a,:))*gamma(a,:)') * S(a,i) / N(a);   %sum_k \ ne i} Z_{i,k} \gamma_{a,k} I_{a,k} S_{a,i} / N_a  Don't need to worry about k \ne i as Z_{i,i}=0.
    end
    
    for a=1:na
        
        % Susceptibles
        dS(a,i)= B(a) - lambda(a,i)*S(a,i)*NotInf(a,i) - lambda(a,i)*S(a,i)*CIN(a,i) ...
            + omega(a,i)*nr*R(a,i,nr) + Omega(a,i)*nv*sum(V(a,i,nv+[0:2]*nv)) ...    % sum is over Vaccine Types.
            - mu(a)*S(a,i) - ZgISN(a,i);
            
        % Infections from Susceptibles
        dI(a,i,1) = lambda(a,i)*S(a,i)*NotInf(a,i) + lambda(a,i)*S(a,i)*CIN(a,i) ...
            - (C(:,i)'.*(S(a,:)+Vhat(a,:)))*lambda(a,:)'*I(a,i,1)/N(a)  - gamma(a,i)*I(a,i,1) ...
            -mu(a)*I(a,i,1);
        % Infections from other Vaccine types
        for VT=1:3
            SV=sum(V(a,i,[1:nv]+(VT-1)*nv),3);
            dI(a,i,VT+1) = lambda(a,i)*(1-ProtectiveEffect(a)*OneMinusRho(a,i,VT))*SV*NotInf(a,i) + lambda(a,i)*(1-ProtectiveEffect(a)*OneMinusRho(a,i,VT))*SV*CIN(a,i) ...
                - (C(:,i)'.*(S(a,:)+Vhat(a,:)))*lambda(a,:)'*I(a,i,VT+1)/N(a)  - gamma(a,i)*I(a,i,VT+1) ...
                -mu(a)*I(a,i,VT+1);
        end
        
        % Recovery
        dR(a,i,1) = gamma(a,i)*sum(I(a,i,:),3) + (C(:,i)'.*(S(a,:)+Vhat(a,:)))*lambda(a,:)'*sum(I(a,i,:),3)/N(a) + ZgI(a,i)*(N(a)-R(a,i,1)-Iapprox(a,i))/N(a) ...
            - omega(a,i)*nr*R(a,i,1) - mu(a)*R(a,i,1);
        for n = 2:nr
            dR(a,i,n) = omega(a,i)*nr*R(a,i,n-1) - omega(a,i)*nr*R(a,i,n) ...
                - ((Z(i,:).*Iapprox(a,:))*gamma(a,:)') * R(a,i,n) / N(a) ...
                - mu(a)*R(a,i,n);
        end
                
         
        % Vaccination sum over vaccination types....
        for VT=1:3
            k=1+(VT-1)*nv; % index by vaccine state then vaccine type.
            dV(a,i,k) = - lambda(a,i)*(1-ProtectiveEffect(a)*OneMinusRho(a,i,VT))*V(a,i,k)*NotInf(a,i) ...
                - lambda(a,i)*(1-ProtectiveEffect(a)*OneMinusRho(a,i,VT))*V(a,i,k)*CIN(a,i) ...
                - Omega(a,i)*nv*V(a,i,k) - mu(a)*V(a,i,k) - ((Z(i,:).*Iapprox(a,:))*gamma(a,:)') * V(a,i,k) / N(a);
            for n = 2:nv
                k=n+(VT-1)*nv;
                dV(a,i,k) = Omega(a,i)*nv*V(a,i,k-1) - lambda(a,i)*(1-ProtectiveEffect(a)*OneMinusRho(a,i,VT))*V(a,i,k)*NotInf(a,i) ...
                    - lambda(a,i)*(1-ProtectiveEffect(a)*OneMinusRho(a,i,VT))*V(a,i,k)*CIN(a,i) ...
                    - Omega(a,i)*nv*V(a,i,k) - mu(a)*V(a,i,k) - ((Z(i,:).*Iapprox(a,:))*gamma(a,:)') * V(a,i,k) / N(a);
            end
        end
       
        if a==2  % first vaccine
            dS(a,i) = dS(a,i) + mu(a-1)*(1-v(a-1,i))*S(a-1,i);
            dI(a,i,:) = dI(a,i,:) + mu(a-1)*I(a-1,i,:);
            dR(a,i,:) = dR(a,i,:) + mu(a-1)*R(a-1,i,:);
            dV(a,i,:) = dV(a,i,:) + mu(a-1)*V(a-1,i,:);
            
            k=1+(VaccType-1)*nv;
            dV(a,i,k) = dV(a,i,k) + mu(a-1)*v(a-1,i)*S(a-1,i);           
        end
        if a==3  % second vaccine
            % Only people vaccinated with the first vaccine, and still in
            % class V will remain in the class.
            Q=v(a-1,i)/v(a-2,i); Q(v(a-1,i)==0)=0; QQ=(1-Q)*(1-OneDoseEffect);
            % The V's not vaccinated a second time either stay where they
            % are or go to S depending on the size of OneDoseEffect
            dS(a,i)   = dS(a,i)   + mu(a-1)*S(a-1,i) + mu(a-1)*QQ*sum(V(a-1,i,:),3);
            dI(a,i,:) = dI(a,i,:) + mu(a-1)*I(a-1,i,:);
            dR(a,i,:) = dR(a,i,:) + mu(a-1)*R(a-1,i,:);
            dV(a,i,:) = dV(a,i,:) + mu(a-1)*(1-QQ)*V(a-1,i,:); 
        end
        if a>3 % older ages, if any vaccination it's random.
            dS(a,i) = dS(a,i) + mu(a-1)*(1-v(a-1,i))*S(a-1,i);
            dI(a,i,:) = dI(a,i,:) + mu(a-1)*I(a-1,i,:);
            dR(a,i,:) = dR(a,i,:) + mu(a-1)*(1-v(a-1,i))*R(a-1,i,:);
            dR(a,i,1) = dR(a,i,1) + mu(a-1)*v(a-1,i)*sum(R(a-1,i,:),3); % Put recovered vaccinated people back into the R1 class
            dV(a,i,:) = dV(a,i,:) + mu(a-1)*V(a-1,i,:);
            
            OlderVaccType=3;
            k=1+(OlderVaccType-1)*nv;
            dV(a,i,k) = dV(a,i,k) + mu(a-1)*v(a-1,i)*S(a-1,i);   
        end

        dTotal=dS(a,i)+sum(dI(a,i,:),3)+sum(dR(a,i,:),3)+sum(dV(a,i,:),3);
        dS(a,i)=dS(a,i)-dTotal*S(a,i)/N(a);
        dI(a,i,:)=dI(a,i,:)-dTotal*I(a,i,:)/N(a);
        dR(a,i,:)=dR(a,i,:)-dTotal*R(a,i,:)/N(a);
        dV(a,i,:)=dV(a,i,:)-dTotal*V(a,i,:)/N(a);
        
        
    end
end

dydt = [reshape(dS,1,[]) reshape(dI,1,[]) reshape(dR,1,[]) reshape(dV,1,[])]';



    

