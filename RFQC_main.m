clear all
clc

%% Initial values of the Riemann problem
p_0 = 2e6; p_1 = 1e5;
rho_0 = 300; rho_1 = 2;
u_0 = 150; u_1 = 150;
%% Discretization
N = 500;
x1 = 0.0; x2 = 1; x3 = 0.5; x4 = 1;
dx = (x2 - x1) / N;    
x = linspace(x1, x2, N);

%% Regularization
gamma = 1.0 * dx;  %Regularization parameter
N_r = 2;                   %Regularized one-sided grid number
phi_x = 0.5 * (1 - tanh((x - x3) / gamma));
phi_x(x < x3 - N_r*dx) = 1.0;
phi_x(x > x3 + N_r*dx) = 0.0;

rho0 = rho_0 .* phi_x + rho_1 .* (1 - phi_x);
p0   = p_0   .* phi_x + p_1   .* (1 - phi_x);
u0   = u_0   .* (x <= x3) + u_1 .* (x > x3);

%% Initialization
[c0,e0,~,T0]= cal_eq_parameter(p0,rho0);
[ xiS,E0S,gammaS, Pi  ] = cal_xiS_and_e0S(c0,e0,T0,p0,rho0);
W_0 = [rho0; u0 ;p0;xiS;E0S];
U_0 = W_to_U(W_0);

W_1 = W_0;
c1 = c0;
u1= u0;
steps = 0;
current_time = 0;

disp('Initialization complete, calculation begins'); 
%% Calculation
CFL = 0.5;
flag = 1;
maxSteps = 1e7;
time = 6e-4;
tic
while (flag)
    
    dt = CFL*dx/max(max(abs(u1)+c1));
    
    if steps >= maxSteps 
        disp('WARNING: maxSteps reached!');
        break;
    end
    if current_time+dt >= time 
        dt = time-current_time;
        flag = 0;
    end
    
    if mod(steps, 10) == 0 
        disp(['Update flow field, current time ' num2str(current_time) '，current step '  num2str(steps)]); 
    end
    
    F_U = cal_flux(W_1,N);
    U_1 = U_0 - dt/dx * F_U;
    W_1 =  U_to_W(U_1);
    
    F_U = cal_flux(W_1,N);
    U_2 = 3/4*U_0+1/4*(U_1 - dt/dx * F_U);
    W_1 =  U_to_W(U_2);
    
    F_U = cal_flux(W_1,N);
    U = 1/3*U_0 + 2/3*(U_2 - dt/dx * F_U);
    
    % boundary conditions
    U(:,1:2) = [U(:,3),U(:,3)];
    U(:,N-1:N) = [U(:,N-2),U(:,N-2)];
    W_1 =  U_to_W(U);
    rho1 = W_1(1,:);
    u1 = W_1(2,:);
    p1 = W_1(3,:);
    
    % re-projection
    [c1,e1,~,T1,alpha1]= cal_eq_parameter(p1,rho1);
    e2 = (U(3,:) - 0.5*rho1.*u1.^2) ./rho1;
    [ xiS,E0S,gammaS, Pi] = cal_xiS_and_e0S(c1,e1,T1,p1,rho1);
    W_1 = [rho1; u1 ;p1;xiS;E0S];
    U_0 =  W_to_U(W_1);
    
    current_time = current_time+dt;
    steps = steps+1;
    
    
end
disp(['Calculation complete, physical time ' num2str(current_time) 's']); 
toc

%% Plot
rho1 = W_1(1,:);
u1 = W_1(2,:);
p1   = W_1(3,:);
[c1,e1,s1,T1]=cal_eq_parameter(p1,rho1);

result = [x',rho1',u1',p1',T1',c1'];

figure(1);
subplot(2,3,1)      % rho
plot(x,p1,'-r','linewidth',2)
set(gca, 'FontName', 'Times New Roman', 'FontSize', 14);
xlabel('x');
ylabel('p');
grid on
subplot(2,3,2)      
plot(x,u1,'-b','linewidth',2)
set(gca, 'FontName', 'Times New Roman', 'FontSize', 14);
xlabel('x');
ylabel('u');
grid on
subplot(2,3,3)  
plot(x,T1,'-k','linewidth',2)
set(gca, 'FontName', 'Times New Roman', 'FontSize', 14);
xlabel('x');
ylabel('T');
grid on
subplot(2,3,4)     
plot(x,rho1,'-m','linewidth',2)
set(gca, 'FontName', 'Times New Roman', 'FontSize', 14);
xlabel('x');
ylabel('rho');
grid on
subplot(2,3,5)      
plot(x,c1,'-b','linewidth',2)
set(gca, 'FontName', 'Times New Roman', 'FontSize', 14);
xlabel('x');
ylabel('cw');
grid on
sgtitle('Riemann problem of Doedecane t = 0.6ms', 'FontSize', 16);
subplot(2,3,6)    
plot(x,alpha1,'-b','linewidth',2)
set(gca, 'FontName', 'Times New Roman', 'FontSize', 14);
xlabel('x');
ylabel('ma');
xlim([0.4,0.6])
grid on
sgtitle('Riemann problem of Doedecane t = 0.6ms', 'FontSize', 16);







