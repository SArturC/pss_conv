close all; clear all; clc

f_exc   = 100;

fname = 'boost_response.csv';

M = readmatrix(fname, "NumHeaderLines", 1);

t     = M(:,1);
vctrl = M(:,2);
il    = M(:,3);
vout  = M(:,4);
io    = M(:,5);

% Perturbação no duty-cycle
figure
plot(t, 1e2*vctrl, 'LineWidth', 2)
grid on
xlabel('Tempo (s)')
ylabel('\Delta d / 1e2')
title('Perturbação no Duty Cycle')

% Corrente do indutor
figure
plot(t, il, 'LineWidth', 2)
grid on
xlabel('Tempo (s)')
ylabel('i_L (A)')
title('Corrente do Indutor')

% Tensão de saída
figure
plot(t, vout, 'LineWidth', 2)
grid on
xlabel('Tempo (s)')
ylabel('v_o (V)')
title('Tensão de Saída')

% Corrente da carga
figure
plot(t, io, 'LineWidth', 2)
grid on
xlabel('Tempo (s)')
ylabel('i_o (A)')
title('Corrente da Carga')

% Frequência de excitação
w0 = 2*pi*f_exc;
% Duração da janela
T = t(end) - t(1);
% Referência temporal
tau = t - t(1);
dt = diff(t);
dt = [dt(1); dt];

% Remoção da componente DC (média ponderada no tempo)
d_dc  = trapz(t,vctrl)/T;
vo_dc = trapz(t,vout)/T;

d_ac  = vctrl  - d_dc;
vo_ac = vout - vo_dc;

% Referências do lock-in
c_ref = cos(w0*tau);
s_ref = sin(w0*tau);

% Demodulação síncrona
DI = 2/T * sum((d_ac.*c_ref) .* dt);
DQ = 2/T * sum((d_ac.*s_ref) .* dt);

YI = 2/T * sum((vo_ac.*c_ref) .* dt);
YQ = 2/T * sum((vo_ac.*s_ref) .* dt);

% Índice de passividade
% nuF = (YI*DI + YQ*DQ)/(DI^2 + DQ^2);

% Fasores complexos
D = DI + 1j*DQ;
Y = YI + 1j*YQ;

% Função de transferência identificada
Ghat = Y/D;

% Índice de passividade
nuF = real(Ghat);

% Módulo e fases
amp_y = abs(Y);

phi_d = angle(D);
phi_y = angle(Y);
phi_G = -angle(Ghat);

% Conversão para graus
phi_d_deg = rad2deg(phi_d);
phi_y_deg = rad2deg(phi_y);
phi_G_deg = rad2deg(phi_G);

% Reconstrução
% amp_y = sqrt(YI^2 + YQ^2);
y_rec = amp_y*cos(w0*(t) - phi_y);

plot(t,vo_ac,'LineWidth',1.2)
hold on
plot(t,y_rec,'--','LineWidth',1.5)

grid on
xlabel('Tempo (s)')
ylabel('Saída')

legend('Original','Rebuilt')

title('Lock-in Output Signal Reconstruction')

fprintf('IFP = %.1f\n',nuF)
fprintf('fase y = %.1f °\n',phi_y_deg)
fprintf('fase G = %.1f °\n',phi_G_deg)