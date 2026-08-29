function [q,v] = rk4_quadratico(dt,A,B,G,A_mid,B_mid,G_mid,q0,v0)
% RK4_QUADRATICO
% Integra a EDO nao linear:
%
%   q'' = A(t) - B(t)q - G(t)q'|q'|

N = numel(A);

q = zeros(N,1);
v = zeros(N,1);

q(1) = q0;
v(1) = v0;

for i = 1:N-1

    k1_q = v(i);
    k1_v = A(i) - B(i)*q(i) - G(i)*v(i)*abs(v(i));

    q2 = q(i) + dt*k1_q/2;
    v2 = v(i) + dt*k1_v/2;

    k2_q = v2;
    k2_v = A_mid(i) - B_mid(i)*q2 - G_mid(i)*v2*abs(v2);

    q3 = q(i) + dt*k2_q/2;
    v3 = v(i) + dt*k2_v/2;

    k3_q = v3;
    k3_v = A_mid(i) - B_mid(i)*q3 - G_mid(i)*v3*abs(v3);

    q4 = q(i) + dt*k3_q;
    v4 = v(i) + dt*k3_v;

    k4_q = v4;
    k4_v = A(i+1) - B(i+1)*q4 - G(i+1)*v4*abs(v4);

    q(i+1) = q(i) + dt/6*(k1_q + 2*k2_q + 2*k3_q + k4_q);
    v(i+1) = v(i) + dt/6*(k1_v + 2*k2_v + 2*k3_v + k4_v);

end

end
