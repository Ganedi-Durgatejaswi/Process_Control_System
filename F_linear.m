function y = F_linear(t,x,Tc_dev,Cai_dev,Ti_dev)

global A_mat B_mat D_mat

d_dev = [Cai_dev; Ti_dev];

y = A_mat*x + B_mat*Tc_dev + D_mat*d_dev;

end