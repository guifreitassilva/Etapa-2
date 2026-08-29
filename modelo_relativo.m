function S = modelo_relativo(t,P)
% MODELO_RELATIVO
% Calcula os coeficientes instantaneos da EDO relativa:
%
%   q'' = A(t) - B(t)q - G(t)q'|q'|
%
% alem das grandezas auxiliares usadas nos Itens B-E.

h = mod(t/3600,24);

%% Ciclo termico

Tmin = -60;
Tmax = 20;
beta = 5;

T_C = Tmin*ones(size(t));

% 08-09 h
ind = h >= 8 & h < 9;
s = h(ind)-8;
r = (1-exp(-beta*s))/(1-exp(-beta));
T_C(ind) = Tmin + (Tmax-Tmin).*r;

% 09-18 h
ind = h >= 9 & h < 18;
T_C(ind) = Tmax;

% 18-20 h: resfriamento exponencial
ind = h >= 18 & h < 20;
s = (h(ind)-18)/2;
r = (1-exp(-beta*s))/(1-exp(-beta));
T_C(ind) = Tmax - (Tmax-Tmin).*r;

%% Massa, rigidez e forca

T_K = T_C + 273.15;
V_b = P.m_he*P.R_he.*T_K/P.p20;

mb_adc = P.Ca_b*P.rho_ar.*V_b;
m1 = P.m_b + P.m_he + mb_adc;
m2 = P.m_cap_ef;
m_red = (m1*m2)./(m1+m2);

E = P.E20.*(1 + 0.47*(20-T_C)/95);

R_b = (3*V_b/(4*pi)).^(1/3);
theta = asin(R_b/P.L_cab);

k_axial = E*P.A_eq_cab/P.L_cab;
T0_cab = P.m_c*P.g./(4*cos(theta));
k_geo = (T0_cab/P.L_cab).*sin(theta).^2;

k_eq = 4*(k_axial.*cos(theta).^2 + k_geo);

Empuxo = P.rho_ar.*V_b*P.g;
Delta_E = Empuxo - P.Eref;
F_rel = (m2./(m1+m2)).*Delta_E;

A = F_rel./m_red;
B = k_eq./m_red;

%% Arrasto quadratico equivalente

A_b = pi*R_b.^2;

d_bal = 0.5*P.rho_ar*P.Cd_b.*A_b;
d_cap = 0.5*P.rho_ar*P.Cd_c*P.S_c;

alpha_b = m2./(m1+m2);
alpha_c = m1./(m1+m2);

c_quad = d_bal.*alpha_b.^3 + d_cap.*alpha_c.^3;
G = c_quad./m_red;

%% Saidas

S.T_C = T_C;
S.V_b = V_b;
S.R_b = R_b;
S.A_b = A_b;

S.m1 = m1;
S.m_red = m_red;

S.alpha_b = alpha_b;
S.alpha_c = alpha_c;

S.A = A;
S.B = B;
S.G = G;

S.k_eq = k_eq;
S.c_quad = c_quad;

end
