function [meanInf, Initial_Conditions] = RunForward(N, MixingMatrix, beta, beta_a, betaCOVID, omega, Omega, Gamma, rho, rho2, V_uptake_Elderly, Fitness, Z, Project, y0)
ns = 26; %serotypes
nv = 2; %vaccine classes
nr = 2; %recovery classes
na = 9; %age groups
NN=ns*na;

% Age structured population (England&Wales Census 2021 - Ageing fixed to
% get neutral net change in population.
mu = [1/12, 1/40, 1/54.42, 1/169.92, 1/607.3, 1/1946.8, 1/1308.8, 1/499.72, 1/434.43]';
M=MixingMatrix.*(ones(9,1)*beta_a');

Comp = GetComp(Fitness);

%Initial conditions and normalise
if isempty(y0)
    y0 = [reshape(N*ones(1,ns)*0.99,1,[])'; reshape(N*ones(1,ns)*0.01,1,[])'; zeros(na*ns*3,1); zeros(na*ns*nr,1); zeros(ns*na*3*nv,1)];  % S, I, I1-3, R, V1-3
    tspan=[0 (200*52)];  %stabilization period before 2006
else
    tspan=[0 (20*52)];  %run for 20 years
end
for a=1:9
    for i=1:26
        k=(9*(i-1)+a):(9*26):length(y0);
        y0(k)=y0(k)*N(a)/sum(y0(k));
    end
end


Eps=1e-6; % low level of imports.

[t,y,Initial_Conditions] = ODE_iterate(ns,na,nv,nr,M, N, mu, Comp, Gamma,Z, omega, Omega, rho, V_uptake_Elderly, beta, betaCOVID, Eps, tspan, y0, Project);

Inf=y(:,NN+[1:NN])+rho2(1)*y(:,2*NN+[1:NN])+rho2(2)*y(:,3*NN+[1:NN])+rho2(3)*y(:,4*NN+[1:NN]);   % Add up the Carriage with the rho2 scaling.
if length(rho2)>3   % if rho2 is length 4 - use this as the efficacy of PCV20 in the elderly.
    for a=(na-1):na
        Inf(:,na*[1:ns]+a-na)=y(:,NN+na*[1:ns]+a-na) + rho2(1)*y(:,2*NN+na*[1:ns]+a-na) + rho2(2)*y(:,3*NN+na*[1:ns]+a-na) + rho2(4)*y(:,4*NN+na*[1:ns]+a-na); 
    end
end

% Define ANNUAL y's (assuming 52 time-steps in a year)
tmp=cumsum(Inf,1); tmp=tmp(52:52:end,:); 
meanInf=[tmp(1,:); (tmp(2:end,:)-tmp(1:(end-1),:))]/52;
meanInf((end+1):25,:)=NaN;
% Remove the early dynamics and just keep the six years before vaccination
% and the times afterward.


end

    