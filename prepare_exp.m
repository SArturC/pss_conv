function expData = prepare_exp(f_exc,cfg)
% ==========================================================
% PREPARE EXPERIMENT
% Configura o conversor, gera boost_params.inc e calcula
% o IFP e a fase esperados pelo modelo linear.
%
% Entradas:
%   f_exc : frequência de excitação (Hz)
%   cfg   : estrutura opcional de configuração
%
% Saídas:
%   expData.nuF_model : IFP na frequência de excitação
%   expData.phase_model : fase na frequência de excitação (graus)
%   expData.nu_LMI : índice IFP garantido pela LMI
% ==========================================================
    
    if nargin < 2 || isempty(cfg), cfg = struct(); end
    if ~isstruct(cfg) || ~isscalar(cfg), error('cfg deve ser uma estrutura escalar.'); end
    
    defaults.delta_d = 0.01;         defaults.n_cycles = 10;
    defaults.Vs = 10;                defaults.Vco = 30;
    defaults.Io = 2;                 defaults.Fsw = 10e3;
    defaults.dvco = 0.01;            defaults.dIL = 0.1;
    defaults.rL = 0.005;             defaults.t_settle = 70e-3;
    defaults.n_period_settle = 1;    defaults.dt_save = [];
    defaults.dt_max = [];            defaults.plot_model = false;
    defaults.model_nfreq = 1000;     defaults.model_w_min = 10;
    defaults.model_w_max = 1e4*2*pi; defaults.verbose = false;
    
    fields = fieldnames(defaults);
    
    for k = 1:length(fields)
        name = fields{k};
        if ~isfield(cfg,name) || isempty(cfg.(name)), cfg.(name) = defaults.(name); end
    end
    
    if ~isscalar(f_exc) || ~isfinite(f_exc) || f_exc <= 0
        error('A frequência de excitação deve ser um escalar positivo.');
    end
    
    delta_d = cfg.delta_d; n_cycles = cfg.n_cycles;
    
    Vs   = cfg.Vs;   Vco = cfg.Vco;
    Io   = cfg.Io;   Ro  = Vco/Io;
    Fsw  = cfg.Fsw;  Ts  = 1/Fsw;
    dvco = cfg.dvco; dIL  = cfg.dIL;
    rL   = cfg.rL;
    
    dut = 1 - ((Vs/Vco + sqrt((Vs/Vco)^2 - 4*(rL)/Ro))/2);
    IL  = Vs/((1-dut)^2*Ro + rL);
    L   = (Vs/(dIL*IL))*dut*Ts;
    Co  = Io*dut*Ts/(dvco*Vco);

    t_settle = cfg.t_settle;
    n_period_settle = cfg.n_period_settle;
    
    if isempty(cfg.dt_save), dt_save = 1/(50*Fsw);
    else, dt_save = cfg.dt_save; end
    
    if isempty(cfg.dt_max), dt_max = 1/(1000*Fsw);
    else, dt_max = cfg.dt_max; end
    
    t_start = t_settle;
    t_start_save = t_start + n_period_settle/f_exc;
    t_final = t_start_save + n_cycles/f_exc;
    t_meas1 = t_final - 1/Fsw;
    t_meas2 = t_final;
    
    scriptPath = fileparts(mfilename('fullpath'));
    paramFile = fullfile(scriptPath,'boost_params.inc');
    fid = fopen(paramFile,'w');
    if fid == -1
        error('Não foi possível criar boost_params.inc.');
    end
    cleanupFile = onCleanup(@() fclose(fid));

    if cfg.verbose, fprintf(fid,'* Arquivo gerado automaticamente pelo MATLAB\n'); end
    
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
    fprintf(fid,'.param t_start_save = %.12g\n',t_start_save);
    fprintf(fid,'.param t_final  = %.12g\n',t_final);
    
    fprintf(fid,'.param dt_save = %.12g\n',dt_save);
    fprintf(fid,'.param dt_max  = %.12g\n',dt_max);
    
    fprintf(fid,'.param t_meas1 = %.12g\n',t_meas1);
    fprintf(fid,'.param t_meas2 = %.12g\n',t_meas2);
    
    fprintf(fid,'.param n_cycles = %.12g\n',n_cycles);
    fprintf(fid,'.param n_period_settle = %.12g\n',n_period_settle);
    
    clear cleanupFile
    if cfg.verbose, fprintf('Arquivo %s gerado.\n',paramFile); end
    
    A = [-rL/L       -(1-dut)/L;
          (1-dut)/Co  -1/(Co*Ro)];
    B = [Vco/L;
        -IL/Co];
    C = [0 1];
    D = 0;
    sys = ss(A,B,C,D);
    pss = anl_qsr_c(A,B,C,D,'mode','input');
    nu_LMI = pss.del;
    w = logspace(log10(cfg.model_w_min),log10(cfg.model_w_max),cfg.model_nfreq);
    Gjw = squeeze(freqresp(sys,w));
    nu_IFP = real(Gjw);
    f_model = w/(2*pi);
    
    phi = unwrap(angle(Gjw))*180/pi;
    w_exc = 2*pi*f_exc;
    G_exc = squeeze(freqresp(sys,w_exc));
    nuF_model = real(G_exc);
    phase_model = rad2deg(angle(G_exc));
    
    if cfg.plot_model
        figure('Name','Linear Model - IFP');
        semilogx(f_model,nu_IFP,'LineWidth',2);
        hold on;
        plot(f_exc,nuF_model,'ro','MarkerSize',8,'MarkerFaceColor','r');
        grid on; xlabel('Frequência (Hz)'); ylabel('IFP');
        title('Frequency-Dependent Input Passivity Index');
        legend('Modelo linear','Frequência de excitação','Location','best');
    
        figure('Name','Linear Model - Phase');
        semilogx(f_model,phi,'LineWidth',2);
        hold on; grid on; xlabel('Frequência (Hz)'); ylabel('Fase (°)');
        title('Frequency Response Phase');
    end
    
    expData.f_exc     = f_exc;     expData.nuF_TF    = nuF_model;
    expData.nu_LMI    = nu_LMI;    expData.phase     = phase_model;
    expData.paramFile = paramFile;
end