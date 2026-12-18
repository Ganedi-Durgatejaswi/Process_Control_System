
function J = optimfunc1(x)
global Pos_Train_Temp_Data1 Pos_Train_Time1
global Pos_Initial_Temp Pos_Delta_Tc Pos_Step_Time

K = x(1);
tau = x(2);
theta = x(3);

t = Pos_Train_Time1(:);
T_model = Pos_Initial_Temp + K*Pos_Delta_Tc .* ...
    (1-exp(-max(t-Pos_Step_Time-theta,0)./tau));

residual = Pos_Train_Temp_Data1(:)-T_model;
J = sum(residual.^2);
end
