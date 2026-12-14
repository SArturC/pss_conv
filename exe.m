close all;
clear;
clc;

% cfg.ngspiceExe = '/usr/bin/ngspice';
cfg.ngspiceExe = '/usr/local/bin/ngspice';

scriptPath = fileparts(mfilename('fullpath'));
cfg.outputDir = fullfile(scriptPath,'frequency_sweep');

% Frequências de excitação
% cfg.frequencies = logspace(0,4,30);
cfg.frequencies = [57 70 80 150];

% Parâmetros da identificação
cfg.nCycles = 10;
cfg.t_meas_start = 0.08;

% Outros parâmetros do conversor
% ...

% Executa o experimento
results = frequency_sweep(cfg);