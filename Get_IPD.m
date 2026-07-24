function [IPD] = Get_IPD(Y,Fi,fa,na,ns)

na=9; ns=26;

IPD = zeros(24,na,ns); %IPD likelihood from 24 years, 9 age groups.

for i=1:26
    ye=[1:size(Y,1)];
    Inf=squeeze(Y(ye,na*i+[1:na]-na)); 
    faInf=(ones(size(Y,1),1)*fa').*Inf;
    IPD(ye,:,i)=faInf*Fi(i);
end
    