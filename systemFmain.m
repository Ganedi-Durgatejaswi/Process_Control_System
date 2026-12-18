%% 
clc
clear all;
close all;

SetGraphics;
% Initial conditions of the process

Cai(1)  = 1 ;                     %DV
Ti(1)=350;                        %DV
Tc(1)=300;                        %MV
                          

var_initial  = [0.5, 350];      % initial paramaters given questions Ca(0)=0.5;T(0)=350
sample_t = 1;                           % sampling time of the measurement

% Task 1: To obtain steady state concentration (Ca1, T1) for constant input (Cao & To)


for i = 1:1:500

[t,var] = ode45(@NonLinearF,[0 1],var_initial,[],Cai(1),Ti(1),Tc(1));

var_profile(i,1) = var(end,1);                            % saving the end value (i.e. sample time 1) of the integration of concentration in reactor1 

var_profile(i,2) = var(end,2);                           % saving the end value (i.e. sample time 1) of the integration of concentration in reactor2 

Time_profile(i,1) = i;

var_initial =  [var_profile(end,1), var_profile(end,2)];        % guess for the next integration (i.e. i+1)

end


var_ss = [var_profile(end,1), var_profile(end,2)];              % Saving the steady state value as Ca_ss

T_ss=var_profile(end,2);
disp(T_ss)
figure(1)
subplot(2,1,1), plot(Time_profile(:),var_profile(:,1),'b'), xlabel('Time'), ylabel('Concentration A')
subplot(2,1,2), plot(Time_profile(:),var_profile(:,2),'b'), xlabel('Time'), ylabel('Temperature')

% Task 2: To obtain step response data of Ca1 & Ca2 for change in the manipulated input
% variable (Cao)

for i = 1:1:850

    if i < 150
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300;

    elseif i >= 150 && i < 250
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*1.03;

    elseif i >= 250 && i < 350
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*1.06;

    elseif i >= 350 && i < 450
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*0.94;

    elseif i >= 450 && i < 550
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*0.97;

    elseif i >= 550 && i < 650
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*1.25;

    elseif i >= 650 && i < 750
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*1.40;

    elseif i >= 750 && i < 850
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*0.75;

    else
        Cai(i) = 1;
        Ti(i) = 350;
        Tc(i) = 300*0.60;
    end

end
figure(2)
plot(1:850,Tc(:),'b'), xlabel('Time'), ylabel('Manipulated variable (Tc)')




for i = 1:1:850

 wk1(i)=sqrt(0.02*T_ss)*randn;  
end

% Carrying out dynamic simulation for change in the input variable

var_initial2 = var_ss;       % steady state concentration (Ca1, Ca2) value given as initial value for ODE solver

for i = 1:1:850

[t,var] = ode45(@NonLinearF,[0 1],var_initial2,[],Cai(i),Ti(i),Tc(i)) ;

var_step_profile(i,1) = var(end,1);                       % saving the end value (i.e. sample time 1) of the integration. 

var_step_profile(i,2) = var(end,2) + wk1(i);         % saving the end value (i.e. sample time 1) of the integration. 

Time_step_profile(i,1) = i;

var_initial2 =  [var(end,1), var(end,2)];                  % guess for the next integration (i.e. i+1)

end


figure(3)

subplot(2,1,1), plot(Time_step_profile(:,1),var_step_profile(:,1),'b'), xlabel('Time'), ylabel('Concentration of A ')
subplot(2,1,2), plot(Time_step_profile(:,1),var_step_profile(:,2),'b'), xlabel('Time'), ylabel('Temperature')


save Open_Loop_Simulation_Data_CSTR
Ca_ss = var_ss(1);
T_ss = var_ss(2);

Tc_ss = Tc(1);
Cai_ss = Cai(1);
Ti_ss = Ti(1);

Z_vec = [Ca_ss T_ss Tc_ss Cai_ss Ti_ss]';
global A_mat B_mat D_mat
Jacob_mat = Num_Jacobian_CSTR('F_Jacobian',Z_vec);

A_mat = Jacob_mat(:,1:2);
B_mat = Jacob_mat(:,3);
D_mat = Jacob_mat(:,4:5);


a_dev_initial = [0;0];

for i = 1:850

    Tc_dev(i) = Tc(i) - Tc_ss;
    Cai_dev(i) = Cai(i) - Cai_ss;
    Ti_dev(i) = Ti(i) - Ti_ss;

    [t,a_dev] = ode45(@F_linear,[0 1],a_dev_initial,[],Tc_dev(i),Cai_dev(i),Ti_dev(i));

    Ca_dev_profile(i,1) = a_dev(end,1);
    T_dev_profile(i,1) = a_dev(end,2);

    Ca_linear_profile(i,1) = Ca_dev_profile(i,1) + Ca_ss;

    T_linear_profile(i,1) = T_dev_profile(i,1) + T_ss + wk1(i);

    Time_linear_profile(i,1) = i;

    a_dev_initial = a_dev(end,:)';

end


figure(4)

subplot(2,1,1)
plot(Time_linear_profile,Ca_linear_profile,'r')
xlabel('Time')
ylabel('Linear Concentration')

subplot(2,1,2)
plot(Time_linear_profile,T_linear_profile,'r')
xlabel('Time')
ylabel('Linear Temperature')


figure(5)

subplot(2,1,1)
plot(Time_step_profile,var_step_profile(:,1),'b', ...
     Time_linear_profile,Ca_linear_profile,'r--')
xlabel('Time')
ylabel('Concentration A')
legend('Nonlinear','Linear')

subplot(2,1,2)
plot(Time_step_profile,var_step_profile(:,2),'b', ...
     Time_linear_profile,T_linear_profile,'r--')
xlabel('Time')
ylabel('Temperature')
legend('Nonlinear','Linear')
figure(6)
subplot(2,1,1)
plot(Time_step_profile,var_step_profile(:,1)-Ca_linear_profile,'b')
xlabel('Time')
ylabel('Conc error')
subplot(2,1,2)
plot(Time_step_profile,var_step_profile(:,2)-T_linear_profile,'r')
xlabel('Time')
ylabel('TEMP error')


C_mat = [0 1];

D_tf = [0 0 0];

B_all = [B_mat D_mat];

sys = ss(A_mat,B_all,C_mat,D_tf);


[num1,den1] = ss2tf(A_mat,B_all,C_mat,D_tf,1);
G_Tc = tf(num1,den1);

[num2,den2] = ss2tf(A_mat,B_all,C_mat,D_tf,2);
G_Cai = tf(num2,den2);

[num3,den3] = ss2tf(A_mat,B_all,C_mat,D_tf,3);
G_Ti = tf(num3,den3);


poles = eig(A_mat);

if all(real(poles) < 0)

    disp('System is STABLE')

else

    disp('System is UNSTABLE')

end


disp('Transfer function Tc -> T')
G_Tc

disp('Transfer function Cai -> T')
G_Cai

disp('Transfer function Ti -> T')
G_Ti

disp('Poles of the system')
disp(poles)

disp('Zeros of Tc -> T transfer function')
disp(tzero(G_Tc))


save Open_Loop_Simulation_Data_CSTR
save PartB_SystemF


global Pos_Train_Temp_Data1 Neg_Train_Temp_Data1
global Pos_Train_Time1 Neg_Train_Time1
global Pos_Initial_Temp Neg_Initial_Temp
global Pos_Delta_Tc Neg_Delta_Tc
global Pos_Step_Time Neg_Step_Time

Total_output_Temperature = var_step_profile(:,2);
Total_Sampling_Time_Profile = Time_step_profile(:,1);
Tc_input = Tc(:);


Pos_Step_Time = 249;
Pos_Initial_Temp = Total_output_Temperature(Pos_Step_Time);
Pos_Delta_Tc = Tc_input(Pos_Step_Time+1)-Tc_input(Pos_Step_Time);
Pos_Data = Total_output_Temperature(250:349);
Pos_Time = Total_Sampling_Time_Profile(250:349);


Neg_Step_Time = 349;
Neg_Initial_Temp = Total_output_Temperature(Neg_Step_Time);
Neg_Delta_Tc = Tc_input(Neg_Step_Time+1)-Tc_input(Neg_Step_Time);
Neg_Data = Total_output_Temperature(350:449);
Neg_Time = Total_Sampling_Time_Profile(350:449);

% 70% training data and 30% validation data
Pos_Train_Temp_Data1 = Pos_Data(1:70);
Pos_Train_Time1 = Pos_Time(1:70);
Neg_Train_Temp_Data1 = Neg_Data(1:70);
Neg_Train_Time1 = Neg_Time(1:70);

Pos_Validation_Data = Pos_Data(71:100);
Pos_Validation_Time = Pos_Time(71:100);
Neg_Validation_Data = Neg_Data(71:100);
Neg_Validation_Time = Neg_Time(71:100);

% Decision variables:
% x(1) = Process gain K
% x(2) = Time constant tau
% x(3) = Time delay theta

Lo_Bound = [-1000 0.000001 0.01];
Up_Bound = [1000 1500 99];
x_initial_guess = [7 100 1];

options = optimset('Display','iter', ...
                   'TolX',1e-10, ...
                   'TolFun',1e-10, ...
                   'MaxFunEvals',5000, ...
                   'MaxIter',2000);

[optimal_x_pos,fval_pos,exitflag_pos] = ...
    fmincon(@optimfunc1,x_initial_guess,[],[],[],[], ...
    Lo_Bound,Up_Bound,[],options);

pos_process_gain = optimal_x_pos(1);
pos_time_constant = optimal_x_pos(2);
pos_time_delay = optimal_x_pos(3);

disp('===== POSITIVE STEP MODEL PARAMETERS =====');
fprintf('Process Gain K = %f\n',pos_process_gain);
fprintf('Time Constant tau = %f min\n',pos_time_constant);
fprintf('Time Delay theta = %f min\n',pos_time_delay);

[optimal_x_neg,fval_neg,exitflag_neg] = ...
    fmincon(@optimfunc2,x_initial_guess,[],[],[],[], ...
    Lo_Bound,Up_Bound,[],options);

neg_process_gain = optimal_x_neg(1);
neg_time_constant = optimal_x_neg(2);
neg_time_delay = optimal_x_neg(3);

disp('===== NEGATIVE STEP MODEL PARAMETERS =====');
fprintf('Process Gain K = %f\n',neg_process_gain);
fprintf('Time Constant tau = %f min\n',neg_time_constant);
fprintf('Time Delay theta = %f min\n',neg_time_delay);

% Average of the independently estimated positive and negative parameters
Overall_process_gain = (pos_process_gain + neg_process_gain)/2;
Overall_time_constant = (pos_time_constant + neg_time_constant)/2;
Overall_time_delay = (pos_time_delay + neg_time_delay)/2;

G_FOPTD = tf(Overall_process_gain,[Overall_time_constant 1], ...
             'InputDelay',Overall_time_delay);

disp('===== AVERAGE FOPTD TRANSFER FUNCTION =====');
G_FOPTD

% Positive-step validation using the positive-step parameter estimates
Pos_Plant_Data = Pos_Validation_Data(:);
Pos_Model_Response = Pos_Initial_Temp + ...
    pos_process_gain*Pos_Delta_Tc .* ...
    (1-exp(-max(Pos_Validation_Time-319-pos_time_delay,0) ./ ...
    pos_time_constant));

% Negative-step validation using the negative-step parameter estimates
Neg_Plant_Data = Neg_Validation_Data(:);
Neg_Model_Response = Neg_Initial_Temp + ...
    neg_process_gain*Neg_Delta_Tc .* ...
    (1-exp(-max(Neg_Validation_Time-419-neg_time_delay,0) ./ ...
    neg_time_constant));

Pos_RMSE = sqrt(mean((Pos_Plant_Data-Pos_Model_Response).^2));
Neg_RMSE = sqrt(mean((Neg_Plant_Data-Neg_Model_Response).^2));

disp('Positive Validation RMSE:');
disp(Pos_RMSE);
disp('Negative Validation RMSE:');
disp(Neg_RMSE);

figure(7)
plot(1:length(Pos_Plant_Data),Pos_Plant_Data,'b', ...
     1:length(Pos_Plant_Data),Pos_Model_Response,'r--','LineWidth',1.2)
legend('Plant Data','Model Response')
xlabel('Validation Sampling Instants')
ylabel('Temperature (K)')
title('Positive Step Change Validation')
grid on

figure(8)
plot(1:length(Neg_Plant_Data),Neg_Plant_Data,'b', ...
     1:length(Neg_Plant_Data),Neg_Model_Response,'r--','LineWidth',1.2)
legend('Plant Data','Model Response')
xlabel('Validation Sampling Instants')
ylabel('Temperature (K)')
title('Negative Step Change Validation')
grid on

disp('========== SYSTEM F PART-C RESULTS ==========');
fprintf('\nPositive Step Model\n');
fprintf('Gain = %f\n',pos_process_gain);
fprintf('Time Constant = %f min\n',pos_time_constant);
fprintf('Time Delay = %f min\n',pos_time_delay);
fprintf('\nNegative Step Model\n');
fprintf('Gain = %f\n',neg_process_gain);
fprintf('Time Constant = %f min\n',neg_time_constant);
fprintf('Time Delay = %f min\n',neg_time_delay);
fprintf('\nAverage FOPTD Model\n');
fprintf('Gain = %f\n',Overall_process_gain);
fprintf('Time Constant = %f min\n',Overall_time_constant);
fprintf('Time Delay = %f min\n',Overall_time_delay);
disp('Positive Validation RMSE:'); disp(Pos_RMSE);
disp('Negative Validation RMSE:'); disp(Neg_RMSE);
disp('Overall FOPTD Transfer Function:');
G_FOPTD

save SystemF_PartC_Results

disp('All Part-C results saved successfully.');


% Steady-state values obtained in Part A / Part B
Ca_ss = var_ss(1);
T_ss = var_ss(2);
Tc_ss = Tc(1);
Cai_ss = Cai(1);
Ti_ss = Ti(1);
sample_t = 1;


Kp = Overall_process_gain;
Tau_P = Overall_time_constant;
Tau_D = Overall_time_delay;

if abs(Kp) < 1e-12
    error('Estimated process gain is approximately zero. Check Part-C parameter estimation.');
end

Tau_cl = Tau_P/2;
K_c = (1/Kp)*(Tau_P/(Tau_cl+Tau_D));
Kc_PI = K_c;
Tau_I = Tau_P;

% Recalculate linearized plant matrices at the steady state
global A_mat B_mat D_mat
Z_vec = [Ca_ss T_ss Tc_ss Cai_ss Ti_ss]';
Jacob_mat = Num_Jacobian_CSTR('F_Jacobian',Z_vec);
A_mat = Jacob_mat(:,1:2);
B_mat = Jacob_mat(:,3);
D_mat = Jacob_mat(:,4:5);

% Select the control problem and plant model
Choice1 = input('Regulatory control (enter 1) or servo control (enter 2): ');
Choice2 = input('P controller (enter 1) or PI controller (enter 2): ');
Choice3 = input('Nonlinear plant (enter 1) or linear plant (enter 2): ');

if ~ismember(Choice1,[1 2]) || ~ismember(Choice2,[1 2]) || ...
        ~ismember(Choice3,[1 2])
    error('Enter only 1 or 2 for each controller/plant selection.');
end

% Initial conditions for closed-loop simulation
N_sim = 850;
a_initial2 = [Ca_ss T_ss];
a_dev_initial = [0;0];
Tc = Tc_ss;
Cai = Cai_ss;
Ti = Ti_ss;

% Preallocate closed-loop variables
y_sp = zeros(N_sim,1);
T_step_profile = zeros(N_sim,1);
Ca_step_profile = zeros(N_sim,1);
Tc_vector = zeros(N_sim,1);
Cai_di = zeros(N_sim,1);
Ti_di = zeros(N_sim,1);
error = zeros(N_sim,1);
Time_closed_loop = (1:N_sim)';

for i = 1:N_sim

    % Setpoint and disturbance profiles
    if Choice1 == 1
        % Regulatory problem: constant setpoint, changing disturbances
        y_sp(i,1) = T_ss;

        if i <= 350
            Cai = Cai_ss;
            Ti = Ti_ss;
        elseif i <= 800
            Cai = Cai_ss + 0.10*Cai_ss;
            Ti = Ti_ss + 0.10*Ti_ss;
        elseif i <= 1250
            Cai = Cai_ss - 0.10*Cai_ss;
            Ti = Ti_ss - 0.10*Ti_ss;
        else
            Cai = Cai_ss;
            Ti = Ti_ss;
        end

    else
        % Servo problem: changing setpoint, constant disturbances
        Cai = Cai_ss;
        Ti = Ti_ss;

        if i <= 300
            y_sp(i,1) = T_ss;
        elseif i <= 900
            y_sp(i,1) = T_ss + 0.10*T_ss;
        elseif i <= 1500
            y_sp(i,1) = T_ss - 0.10*T_ss;
        else
            y_sp(i,1) = T_ss;
        end
    end

    Cai_di(i,1) = Cai;
    Ti_di(i,1) = Ti;

    % Simulate one sampling interval using the selected plant model
    if Choice3 == 1
        [~,a] = ode45(@NonLinearF,[0 sample_t], ...
            a_initial2,[],Cai,Ti,Tc);
        T_step_profile(i,1) = a(end,2);
        Ca_step_profile(i,1) = a(end,1);
        a_initial2 = a(end,:);
    else
        Tc_dev = Tc-Tc_ss;
        Cai_dev = Cai-Cai_ss;
        Ti_dev = Ti-Ti_ss;

        [~,a_dev] = ode45(@F_linear,[0 sample_t], ...
            a_dev_initial,[],Tc_dev,Cai_dev,Ti_dev);
        T_step_profile(i,1) = T_ss+a_dev(end,2);
        Ca_step_profile(i,1) = Ca_ss+a_dev(end,1);
        a_dev_initial = a_dev(end,:)';
    end

    % Temperature measurement and manipulated-variable recording
    y_m = T_step_profile(i,1);
    Tc_vector(i,1) = Tc;

    % Controller error
    error(i,1) = y_sp(i,1)-y_m;

    % Direct-synthesis P or PI controller
    if Choice2 == 1
        % P controller
        Tc = Tc_ss + K_c*error(i,1);
    else
        % PI controller (position form)
        Tc = Tc_ss + Kc_PI*(error(i,1) + ...
            (sample_t/Tau_I)*sum(error(1:i)));
    end
end

% Closed-loop controlled-variable and manipulated-variable plots
figure(9)
subplot(2,1,1)
plot(Time_closed_loop,T_step_profile,'b', ...
     Time_closed_loop,y_sp,'r--','LineWidth',1.1)
xlabel('Time (min)')
ylabel('Temperature (K)')
legend('Controlled Variable','Setpoint')
if Choice1 == 1
    title('Disturbance Rejection')
else
    title('Setpoint Tracking')
end
grid on

subplot(2,1,2)
plot(Time_closed_loop,Tc_vector,'b')
xlabel('Time (min)')
ylabel('Manipulated Variable (Tc)')
grid on

% Disturbance profiles
figure(10)
subplot(2,1,1)
plot(Time_closed_loop,Cai_di,'b')
xlabel('Time (min)')
ylabel('Disturbance (Cai)')
grid on
subplot(2,1,2)
plot(Time_closed_loop,Ti_di,'b')
xlabel('Time (min)')
ylabel('Disturbance (Ti)')
grid on

% Closed-loop performance measure
ClosedLoop_RMSE = sqrt(mean((y_sp-T_step_profile).^2));

disp('========== SYSTEM F PART-D RESULTS ==========');
disp('Steady-State Temperature:'); disp(T_ss);
disp('Steady-State Concentration:'); disp(Ca_ss);
disp('Estimated FOPTD Process Gain:'); disp(Kp);
disp('Estimated FOPTD Time Constant:'); disp(Tau_P);
disp('Estimated FOPTD Time Delay:'); disp(Tau_D);
disp('Controller Gain Kc:'); disp(K_c);
disp('Integral Time Constant Tau_I:'); disp(Tau_I);
disp('Closed-Loop RMSE:'); disp(ClosedLoop_RMSE);

save result_SystemF_PartD

disp('All Part-D results saved successfully.');



