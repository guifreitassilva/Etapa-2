clear;
clc;
close all;
set(groot,'defaultFigureColor','w')
set(groot,'defaultAxesColor','w')

%% ================================================================
%  ETAPA 2 - BALAO HAPS
%  Itens A a E
%  ================================================================

%% 1. CONSTANTES E PARAMETROS

m_c  = 500;          % Massa da capsula [kg]
m_he = 112;          % Massa de helio [kg]
m_b  = 88;           % Massa do balao [kg]

R_he = 2077.1;       % Constante especifica do helio [J/(kg.K)]
R_ar = 287.05;       % Constante especifica do ar [J/(kg.K)]

Ca_b = 0.5;          % Massa adicionada - balao
Ca_c = 0.122;        % Massa adicionada - capsula

V_c = 13*pi/3;       % Volume da capsula [m^3]

p0 = 1.01325e5;      % Pressao padrao [Pa]
T0 = 288.15;         % Temperatura padrao [K]
g  = 9.80665;        % Gravidade [m/s^2]
L  = -0.0065;        % Gradiente termico [K/m]
y  = 20000;          % Altitude de operacao [m]

% Atmosfera padrao em 20 km
T11 = T0 + L*11000;
p11 = p0*(T11/T0)^(-g/(R_ar*L));
p20 = p11*exp(-g*(y-11000)/(R_ar*T11));
rho_ar = p20/(R_ar*T11);

% Capsula
mc_adc   = Ca_c*rho_ar*V_c;
m_cap_ef = m_c + mc_adc;

% Vectran
E20         = 65e9;       % [Pa]
rho_vectran = 1470;       % [kg/m^3]
mu_cab      = 0.0103;     % [kg/m]
L_cab       = 30;         % [m]
A_eq_cab    = mu_cab/rho_vectran;

%% ================================================================
%  ITEM A - FREQUENCIAS E MODOS NATURAIS
%  ================================================================

T_A_C = -75:1:20;
T_A   = T_A_C + 273.15;

V_b_A = m_he*R_he.*T_A/p20;

mb_adc_A  = Ca_b*rho_ar.*V_b_A;
m_bal_efA = m_b + m_he + mb_adc_A;

E_A = E20.*(1 + 0.47*(20-T_A_C)/95);

R_b_A = (3*V_b_A/(4*pi)).^(1/3);
theta_A = asin(R_b_A/L_cab);

k_axial_A = E_A*A_eq_cab/L_cab;
T0_cab_A  = m_c*g./(4*cos(theta_A));
k_geo_A   = (T0_cab_A/L_cab).*sin(theta_A).^2;

k_eq_A = 4*(k_axial_A.*cos(theta_A).^2 + k_geo_A);

nT = numel(T_A_C);
f_nat = zeros(2,nT);
modos = zeros(2,2,nT);

for i = 1:nT
    M = [m_bal_efA(i), 0;
         0,            m_cap_ef];

    K = k_eq_A(i)*[1 -1; -1 1];

    [Phi,D] = eig(K,M);
    lambda = real(diag(D));
    lambda(abs(lambda) < 1e-8) = 0;

    [lambda,ordem] = sort(lambda);
    Phi = Phi(:,ordem);

    f_nat(:,i) = sqrt(lambda)/(2*pi);

    for j = 1:2
        Phi(:,j) = Phi(:,j)/max(abs(Phi(:,j)));
    end

    modos(:,:,i) = Phi;
end

[f2_min,idx2_min] = min(f_nat(2,:));
[f2_max,idx2_max] = max(f_nat(2,:));

fprintf('\n=========================================\n');
fprintf('ITEM A - FREQUENCIAS NATURAIS\n');
fprintf('=========================================\n');
fprintf('Modo 1: f1 = 0 Hz (corpo rigido)\n');
fprintf('Modo 2: f_min = %.6f Hz em T = %.1f C\n',f2_min,T_A_C(idx2_min));
fprintf('Modo 2: f_max = %.6f Hz em T = %.1f C\n',f2_max,T_A_C(idx2_max));
fprintf('Modo 2 na frequencia minima:\n');
disp(modos(:,2,idx2_min))
fprintf('Modo 2 na frequencia maxima:\n');
disp(modos(:,2,idx2_max))

figure
plot(T_A_C,f_nat(2,:),'LineWidth',1.5)
xlabel('Temperatura [C]')
ylabel('Frequencia natural [Hz]')
title('Item A - Frequencia natural do modo vibratorio')
grid on

%% ================================================================
%  PARAMETROS COMUNS DOS ITENS B-E
%  ================================================================

dt = 0.05;
t_final = 24*3600;

t = (0:dt:t_final)';
t_mid = t(1:end-1) + dt/2;
t_h = t/3600;

N = numel(t);

Tmin = -60;
Tref = Tmin + 273.15;
Vref = m_he*R_he*Tref/p20;
Eref = rho_ar*Vref*g;

P.m_c = m_c;
P.m_he = m_he;
P.m_b = m_b;
P.R_he = R_he;
P.rho_ar = rho_ar;
P.p20 = p20;
P.Ca_b = Ca_b;
P.m_cap_ef = m_cap_ef;
P.E20 = E20;
P.L_cab = L_cab;
P.A_eq_cab = A_eq_cab;
P.g = g;
P.Eref = Eref;

P.Cd_b = 0.55;
P.Cd_c = 0.194;
P.S_c  = pi;

S  = modelo_relativo(t,P);
Sm = modelo_relativo(t_mid,P);

passo_plot = max(1,round(1/dt));
ip = 1:passo_plot:N;

%% ================================================================
%  ITEM B - RESPOSTA NAO AMORTECIDA
%  ================================================================

H0  = zeros(N,1);
H0m = zeros(N-1,1);

[q,v] = rk4_linear(dt,S.A,S.B,H0,Sm.A,Sm.B,H0m,0,0);

y_bal = S.alpha_b.*q;
y_cap = -S.alpha_c.*q;

fprintf('\n=========================================\n');
fprintf('ITEM B - RESPOSTA NAO AMORTECIDA - RK4\n');
fprintf('=========================================\n');
fprintf('Maximo |y_b - y_c| = %.6f m\n',max(abs(q)));
fprintf('Maximo |y_bal| = %.6f m\n',max(abs(y_bal)));
fprintf('Maximo |y_cap| = %.6f m\n',max(abs(y_cap)));

figure

subplot(3,1,1)
plot(t_h(ip),S.T_C(ip),'LineWidth',1.5)
ylabel('Temperatura [C]')
title('Item B - Resposta nao amortecida')
xlim([0 24])
grid on

subplot(3,1,2)
plot(t_h(ip),y_bal(ip),'LineWidth',1.2)
hold on
plot(t_h(ip),y_cap(ip),'LineWidth',1.2)
ylabel('Deslocamento [m]')
legend('Balao','Capsula','Location','best')
xlim([0 24])
grid on

subplot(3,1,3)
plot(t_h(ip),q(ip),'LineWidth',1.2)
xlabel('Tempo [h]')
ylabel('y_b - y_c [m]')
xlim([0 24])
grid on

%% ================================================================
%  ITEM C - FREQUENCIAS AMORTECIDAS
%  ================================================================

v_bal = S.alpha_b.*v;
v_cap = -S.alpha_c.*v;

D_bal = 0.5*rho_ar*P.Cd_b.*S.A_b .* v_bal.*abs(v_bal);
D_cap = 0.5*rho_ar*P.Cd_c*P.S_c .* v_cap.*abs(v_cap);

c_lin = 2*S.c_quad.*abs(v);
H = c_lin./S.m_red;

k_C = S.B.*S.m_red;
omega_n_C = sqrt(k_C./S.m_red);
f_n_C = omega_n_C/(2*pi);

zeta_C = c_lin./(2*sqrt(k_C.*S.m_red));
f_d_C = f_n_C.*sqrt(max(0,1-zeta_C.^2));

[f_d_min,idx_fd_min] = min(f_d_C);
[f_d_max,idx_fd_max] = max(f_d_C);
[zeta_max,idx_zeta_max] = max(zeta_C);

fprintf('\n=========================================\n');
fprintf('ITEM C - FREQUENCIAS AMORTECIDAS\n');
fprintf('=========================================\n');
fprintf('Modo 1: f_d1 = 0 Hz (corpo rigido)\n');
fprintf('Modo 2: f_d,min = %.6f Hz em t = %.3f h\n',f_d_min,t_h(idx_fd_min));
fprintf('Modo 2: f_d,max = %.6f Hz em t = %.3f h\n',f_d_max,t_h(idx_fd_max));
fprintf('zeta_max = %.6e em t = %.3f h\n',zeta_max,t_h(idx_zeta_max));

figure

subplot(3,1,1)
plot(t_h(ip),f_n_C(ip),'LineWidth',1.3)
hold on
plot(t_h(ip),f_d_C(ip),'--','LineWidth',1.3)
ylabel('Frequencia [Hz]')
title('Item C - Frequencias e amortecimento aerodinamico')
legend('Natural','Amortecida','Location','best')
xlim([0 24])
grid on

subplot(3,1,2)
plot(t_h(ip),zeta_C(ip),'LineWidth',1.3)
ylabel('\zeta')
xlim([0 24])
grid on

subplot(3,1,3)
plot(t_h(ip),D_bal(ip),'LineWidth',1.2)
hold on
plot(t_h(ip),D_cap(ip),'LineWidth',1.2)
xlabel('Tempo [h]')
ylabel('Arrasto [N]')
legend('Balao','Capsula','Location','best')
xlim([0 24])
grid on

%% ================================================================
%  ITEM D - RESPOSTA AMORTECIDA
%  ================================================================

[q_am,v_am] = rk4_quadratico( ...
    dt,S.A,S.B,S.G,Sm.A,Sm.B,Sm.G,0,0);

y_bal_am = S.alpha_b.*q_am;
y_cap_am = -S.alpha_c.*q_am;

fprintf('\n=========================================\n');
fprintf('ITEM D - RESPOSTA AMORTECIDA\n');
fprintf('=========================================\n');
fprintf('Maximo |y_b - y_c| = %.6f m\n',max(abs(q_am)));
fprintf('Maximo |y_bal| = %.6f m\n',max(abs(y_bal_am)));
fprintf('Maximo |y_cap| = %.6f m\n',max(abs(y_cap_am)));
fprintf('Maximo |velocidade relativa| = %.6e m/s\n',max(abs(v_am)));

figure

subplot(2,1,1)
plot(t_h(ip),q(ip),'LineWidth',1.2)
hold on
plot(t_h(ip),q_am(ip),'--','LineWidth',1.2)
ylabel('y_b - y_c [m]')
title('Item D - Resposta amortecida')
legend('Nao amortecida','Amortecida','Location','best')
xlim([0 24])
grid on

subplot(2,1,2)
plot(t_h(ip),y_bal_am(ip),'LineWidth',1.2)
hold on
plot(t_h(ip),y_cap_am(ip),'LineWidth',1.2)
xlabel('Tempo [h]')
ylabel('Deslocamento [m]')
legend('Balao','Capsula','Location','best')
xlim([0 24])
grid on

%% ================================================================
%  ITEM E - RESPOSTA COMPLETA
%  Solucao homogenea + particular
%  ================================================================

% Linearizacao do amortecimento do Item C.
H_mid = 0.5*(H(1:end-1) + H(2:end));

% Particular: forca termica presente, condicoes iniciais nulas.
[qp,vp] = rk4_linear( ...
    dt,S.A,S.B,H,Sm.A,Sm.B,H_mid,0,0);

% Homogenea fisica: sem forca e com condicoes iniciais nulas.
A_zero  = zeros(N,1);
Am_zero = zeros(N-1,1);

[qh,vh] = rk4_linear( ...
    dt,A_zero,S.B,H,Am_zero,Sm.B,H_mid,0,0);

q_total = qp + qh;
v_total = vp + vh;

fprintf('\n=========================================\n');
fprintf('ITEM E - RESPOSTA COMPLETA\n');
fprintf('=========================================\n');
fprintf('Maximo solucao homogenea = %.6f m\n',max(abs(qh)));
fprintf('Maximo solucao particular = %.6f m\n',max(abs(qp)));
fprintf('Maximo resposta completa = %.6f m\n',max(abs(q_total)));
fprintf('Para q(0)=0 e q_dot(0)=0, a solucao homogenea fisica e nula.\n');

%% Perturbacao adicional para visualizar a parcela homogenea

q0_pert = 0.001;     % 1 mm
v0_pert = 0;

[qh_pert,vh_pert] = rk4_linear( ...
    dt,A_zero,S.B,H,Am_zero,Sm.B,H_mid,q0_pert,v0_pert);

q_total_pert = qp + qh_pert;

fprintf('\n--- ITEM E - CASO PERTURBADO ---\n');
fprintf('Perturbacao inicial = %.6f m\n',q0_pert);
fprintf('Maximo |q_h| = %.6f m\n',max(abs(qh_pert)));
fprintf('Maximo |q_p| = %.6f m\n',max(abs(qp)));
fprintf('Maximo |q_total| = %.6f m\n',max(abs(q_total_pert)));

ind_zoom = t <= 10;

figure

subplot(2,1,1)
plot(t_h(ip),qh_pert(ip),'LineWidth',1.1)
hold on
plot(t_h(ip),qp(ip),'LineWidth',1.2)
plot(t_h(ip),q_total_pert(ip),'--','LineWidth',1.3)
ylabel('Deslocamento relativo [m]')
title('Item E - Resposta completa: homogenea + particular')
legend('Homogenea perturbada','Particular','Completa','Location','best')
xlim([0 24])
grid on

subplot(2,1,2)
plot(t(ind_zoom),qh_pert(ind_zoom),'LineWidth',1.2)
xlabel('Tempo [s]')
ylabel('q_h [m]')
title('Zoom da resposta homogenea - perturbacao inicial de 1 mm')
grid on
