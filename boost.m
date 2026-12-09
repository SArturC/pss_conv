close all; clear; clc
% =========================================================
%  1. EXPERIMENTO
% ==========================================================
% t_final = 5;
% nsim    = 1e3;
% t = linspace(0,t_final,nsim+1)';
% t_step = 1e-2;

% ==========================================================
% 2. Excitação
% ==========================================================
delta_d = 0.01;      % amplitude
f_exc   = 100;        % Hz
n_cycles = 10;       % número de ciclos desejados

% =========================================================
%  2. PARAMETROS DO CONVERSOR
% ==========================================================
Vs  = 10;
Vco = 30;
Io  = 2;
Ro  = Vco/Io;
Fsw = 10e3;
Ts = 1/Fsw;
dvco = 0.01;
dIL  = 0.1;
rL = 0.005;

% =========================================================
%  3. PONTO DE OPERACAO
% ==========================================================
dut = 1 - ((Vs/Vco + ...
    sqrt((Vs/Vco)^2 - 4*(rL)/Ro))/2);
IL = Vs/((1-dut)^2*Ro + rL);

% ==========================================================
% 4. ELEMENTOS PASSIVOS
% ==========================================================
L  = (Vs/(dIL*IL))*dut*Ts;
Co = Io*dut*Ts/(dvco*Vco);

% ==========================================================
% 3. Simulação
% ==========================================================
t_settle = 70e-3;    % início da perturbação
n_period_settle = 1; % períodos da senoide após o degrau

dt_save = 1/(50*Fsw);    % passo salvo
dt_max  = 1/(1000*Fsw);   % passo máximo integração

t_start = t_settle;
t_final = t_start + (n_period_settle + n_cycles)/f_exc;
t_meas1 = t_final - 1/Fsw;
t_meas2 = t_final;

% ==========================================================
% 5. EXPORTA PARAMETROS PARA O NGSPICE
% ==========================================================

scriptPath = fileparts(mfilename('fullpath'));
fileName = fullfile(scriptPath,'boost_params.inc');

fid = fopen(fileName,'w');

fprintf(fid,'* Arquivo gerado automaticamente pelo MATLAB\n');
fprintf(fid,'.param Vs   = %.12g\n',Vs);
fprintf(fid,'.param Vco  = %.12g\n',Vco);
fprintf(fid,'.param dVco = %.12g\n',dvco*Vco);

fprintf(fid,'.param Io   = %.12g\n',Io);
fprintf(fid,'.param Ro   = %.12g\n',Ro);

fprintf(fid,'.param fsw  = %.12g\n',Fsw);
fprintf(fid,'.param per  = %.12g\n',Ts);

fprintf(fid,'.param dut  = %.12g\n',dut);
fprintf(fid,'.param IL0  = %.12g\n',IL);
fprintf(fid,'.param dIL  = %.12g\n',dIL*IL);

fprintf(fid,'.param L    = %.12g\n',L);
fprintf(fid,'.param Co   = %.12g\n',Co);

fprintf(fid,'.param rL   = %.12g\n',rL);

fprintf(fid,'.param delta_d = %.12g\n',delta_d);
fprintf(fid,'.param f_exc   = %.12g\n',f_exc);

fprintf(fid,'.param t_start = %.12g\n',t_start);
fprintf(fid,'.param t_final  = %.12g\n',t_final);

fprintf(fid,'.param dt_save = %.12g\n',dt_save);
fprintf(fid,'.param dt_max  = %.12g\n',dt_max);

fprintf(fid,'.param t_meas1 = %.12g\n',t_meas1);
fprintf(fid,'.param t_meas2 = %.12g\n',t_meas2);

fclose(fid);

disp('Arquivo boost_params.inc gerado.');

% ============================================================
%  6. MODELO DO CONVERSOR
% =============================================================

A = [-rL/L     -(1-dut)/L  ;
     (1-dut)/Co  -1/(Co*Ro)];
B = [Vco/L;
    -IL/Co];
C = [0  1];
D = 0;

%% Indice IFP em funcao da frequencia

pss = anl_qsr_c(A,B,C,D,'mode','input');
nu = pss.del;  % IFP garantido pela LMI
[a, b] = ss2tf(A,B,C,D);
G = tf(a, b);
% Vetor de frequencias (rad/s)
w = logspace(1, log10(1e4*2*pi), 1000);
% Calculo do indice IFP
nu_IFP = zeros(length(w), 1);

for k = 1:length(w)
    % Resposta em frequencia
    Gw = freqresp(G, w(k));
    % Matriz hermitiana
    H = Gw + Gw';
    % Menor autovalor
    nu_IFP(k) = 0.5 * min(real(eig(H)));
end

semilogx(w/(2*pi),nu_IFP,'LineWidth',2);
xlabel('Frequência (Hz)')
ylabel('IFP')
grid on

%% Fase do Conversor

sys = ss(A,B,C,D);
% Frequência angular
w = logspace(1, log10(1e4*2*pi), 1000);
% Resposta em frequência
Gjw = freqresp(sys,w);
% Dimensões do sistema
[nout, nin, ~] = size(Gjw);

% SISO
if nout == 1 && nin == 1
    Gjw = squeeze(Gjw);
    phi = unwrap(angle(Gjw))*180/pi;

    figure
    semilogx(w/(2*pi),phi,'LineWidth',2);
    xlabel('Frequência (Hz)')
    ylabel('Fase (°)')
    grid on

% MIMO quadrado
elseif nout == nin
    lambda_track = zeros(nout,length(w));
    for k = 1:length(w)
        Gk = Gjw(:,:,k);
        % Decomposição polar
        [Us,~,Vsd] = svd(Gk);
        Up = Us*Vsd';
        lambda = eig(Up);

        if k == 1
            [~,idx] = sort(angle(lambda));
            lambda_track(:,k) = lambda(idx);
        else
            % Associação dos autovalores entre frequências
            previous = lambda_track(:,k-1);
            % Para dimensões maiores que 2:
            % usa todas as permutações possíveis
            perms_idx = perms(1:nout);
            cost = zeros(size(perms_idx,1),1);
            for i = 1:size(perms_idx,1)
                cost(i) = norm(lambda(perms_idx(i,:))-previous);
            end
            [~,idx] = min(cost);
            lambda_track(:,k) = lambda(perms_idx(idx,:));
        end
    end

    % Fase dos autovalores da parte unitária
    phi = unwrap(angle(lambda_track),[],2)*180/pi;


    figure
    semilogx(w/(2*pi),phi,'LineWidth',2);
    xlabel('Frequência (Hz)')
    ylabel('Fase (°)')
    grid on
end


%%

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