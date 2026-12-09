close all; clear; clc
% =========================================================
%  1. EXPERIMENTO
% ==========================================================
t_final = 5;
nsim    = 1e3;
t = linspace(0,t_final,nsim+1)';
t_step = 1e-2;

% =========================================================
%  2. PARAMETROS DO CONVERSOR
% ==========================================================
Vs  = 10;
Ci  = 1e-4;
Vco = 30;
Io  = 2;
Ro  = Vco/Io;
Rinc = -Ro;
F  = 10e3;
Ts = 1/F;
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
fprintf(fid,'.param Rinc = %.12g\n',Rinc);

fprintf(fid,'.param fsw  = %.12g\n',F);
fprintf(fid,'.param per  = %.12g\n',1/F);

fprintf(fid,'.param dut  = %.12g\n',dut);
fprintf(fid,'.param IL0  = %.12g\n',IL);
fprintf(fid,'.param dIL  = %.12g\n',dIL*IL);

fprintf(fid,'.param L    = %.12g\n',L);
fprintf(fid,'.param Co   = %.12g\n',Co);

fprintf(fid,'.param rL   = %.12g\n',rL);

fclose(fid);

disp('Arquivo boost_params.inc gerado.');