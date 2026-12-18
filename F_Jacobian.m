function y = F_Jacobian(Z)

Ca = Z(1);
T = Z(2);
Tc = Z(3);
Cai = Z(4);
Ti = Z(5);

volume = 100;
k = 7e10;
a = 8750;

q = 100;

d = 1000;
C = 0.239;
dH = -5e4;
UA = 5e4;

y(1) = q/volume*(Cai-Ca) ...
    - k*exp(-a/T)*Ca;

y(2) = q/(volume)*(Ti-T) ...
    + (-dH)/(d*C)*k*exp(-a/T)*Ca ...
    + UA/(volume*d*C)*(Tc-T);

y = y';
end