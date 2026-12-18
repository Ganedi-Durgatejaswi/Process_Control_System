function y = NonLinearF(t,x,Cai,Ti,Tc)

volume = 100;
k = 7e10; 
a=8750;          %Ea/R=8750

q=100;

d=1000;          %constants
C=0.239;
dH=-5e4;
UA=5e4;

Ca=x(1);
T=x(2);

y(1) = q/(volume)*(Cai-Ca)-k*exp(-a/T)*Ca;

y(2) = q/(volume)*(Ti-T)+(-dH)/(d*C)*k*exp(-a/T)*Ca+UA/(volume*d*C)*(Tc-T);

y = y';

end