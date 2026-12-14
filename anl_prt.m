close all;
clear;
clc;

% ============================================================
% 1. LEITURA DO ARQUIVO CSV
% ============================================================

scriptPath = fileparts(mfilename('fullpath'));
csvDir = fullfile(scriptPath,'pratico');

files = dir(fullfile(csvDir,'*.csv'));

if isempty(files)
    error('Nenhum arquivo CSV encontrado na pasta pratico.');
elseif numel(files) > 1
    error('Mais de um CSV encontrado. Especifique o arquivo desejado.');
end

csvFile = fullfile(csvDir,files(1).name);

T = readtable(csvFile, ...
    'Delimiter',';', ...
    'DecimalSeparator',',', ...
    'VariableNamingRule','preserve');

% ============================================================
% 2. EXTRAÇÃO DOS DADOS EXPERIMENTAIS
% ============================================================

freq = T.frequencia_Hz;

% Ganhos
G050 = T.D050_ganho_V_por_duty;
G075 = T.D075_ganho_V_por_duty;

% Fases
phi050 = T.D050_fase_graus;
phi075 = T.D075_fase_graus;

% IFP experimental
nuF050 = G050.*cosd(phi050);
nuF075 = G075.*cosd(phi075);

% ============================================================
% 3. ORDENAÇÃO POR FREQUÊNCIA
% ============================================================

[freq,idx] = sort(freq);

nuF050 = nuF050(idx);
nuF075 = nuF075(idx);

phi050 = phi050(idx);
phi075 = phi075(idx);

% Desembrulhamento das fases
phi050 = rad2deg(unwrap(deg2rad(phi050)));
phi075 = rad2deg(unwrap(deg2rad(phi075)));

% ============================================================
% 4. PARÂMETROS DO MODELO MÉDIO
% ============================================================

Vs = 10;

% Pontos de operação
dut_model = [0.50 0.75];

% Parâmetros do conversor
Ro = [100 100];

Fsw = 12e3;
rL = [214.32e-3 214.32e-3];

L  = [2.8e-3 2.8e-3];
Co = [235e-6 235e-6];

% Frequência de avaliação do modelo
f_model = logspace( ...
    log10(min(freq)), ...
    log10(max(freq)), ...
    1000);

w_model = 2*pi*f_model;

% Pré-alocação
nu_model = zeros(length(f_model),2);
phi_model = zeros(length(f_model),2);

% ============================================================
% 5. CÁLCULO DOS MODELOS LINEARES
% ============================================================

for k = 1:2

    dut = dut_model(k);

    % --------------------------------------------------------
    % Ponto de operação
    % --------------------------------------------------------

    Vco = Vs*(1-dut)*Ro(k) / ...
        ((1-dut)^2*Ro(k) + rL(k));

    Io = Vco/Ro(k);

    IL = Vs/((1-dut)^2*Ro(k) + rL(k));

    % --------------------------------------------------------
    % Matrizes do modelo médio
    % --------------------------------------------------------

    A = [-rL(k)/L(k)       -(1-dut)/L(k);
          (1-dut)/Co(k)    -1/(Co(k)*Ro(k))];

    B = [Vco/L(k);
        -IL/Co(k)];

    C = [0 1];

    D = 0;

    sys = ss(A,B,C,D);

    % --------------------------------------------------------
    % Resposta em frequência
    % --------------------------------------------------------

    Gjw = squeeze(freqresp(sys,w_model));

    % IFP
    nu_model(:,k) = real(Gjw(:));

    % Fase
    phi_model(:,k) = rad2deg(unwrap(angle(Gjw(:))));

end

% ============================================================
% 6. ALINHAMENTO DAS FASES
% ============================================================

% Alinha a representação do modelo com a fase experimental,
% evitando diferenças artificiais de múltiplos de 360 graus.

phi_model(:,1) = phi_model(:,1) + ...
    360*round((phi050(1)-phi_model(1,1))/360);

phi_model(:,2) = phi_model(:,2) + ...
    360*round((phi075(1)-phi_model(1,2))/360);

% ============================================================
% 7. EXPERIMENTO D050
% ============================================================

figure('Name','Experimental vs Average Model - D050');

subplot(2,1,1)

semilogx(f_model,nu_model(:,1),'--', ...
    'LineWidth',1.8);

hold on;

semilogx(freq,nuF050,'o', ...
    'LineStyle','none', ...
    'MarkerSize',6, ...
    'LineWidth',1.2);

grid on;
grid minor;

xlabel('Frequency (Hz)');
ylabel('\nu_F');

title('Input Passivity Index - D050');

legend('Average model','Experimental', ...
    'Location','best');


subplot(2,1,2)

semilogx(f_model,phi_model(:,1),'--', ...
    'LineWidth',1.8);

hold on;

semilogx(freq,phi050,'o', ...
    'LineStyle','none', ...
    'MarkerSize',6, ...
    'LineWidth',1.2);

grid on;
grid minor;

xlabel('Frequency (Hz)');
ylabel('Phase (deg)');

title('Phase - D050');

legend('Average model','Experimental', ...
    'Location','best');


% ============================================================
% 8. EXPERIMENTO D075
% ============================================================

figure('Name','Experimental vs Average Model - D075');

subplot(2,1,1)

semilogx(f_model,nu_model(:,2),'--', ...
    'LineWidth',1.8);

hold on;

semilogx(freq,nuF075,'o', ...
    'LineStyle','none', ...
    'MarkerSize',6, ...
    'LineWidth',1.2);

grid on;
grid minor;

xlabel('Frequency (Hz)');
ylabel('\nu_F');

title('Input Passivity Index - D075');

legend('Average model','Experimental', ...
    'Location','best');


subplot(2,1,2)

semilogx(f_model,phi_model(:,2),'--', ...
    'LineWidth',1.8);

hold on;

semilogx(freq,phi075,'o', ...
    'LineStyle','none', ...
    'MarkerSize',6, ...
    'LineWidth',1.2);

grid on;
grid minor;

xlabel('Frequency (Hz)');
ylabel('Phase (deg)');

title('Phase - D075');

legend('Average model','Experimental', ...
    'Location','best');