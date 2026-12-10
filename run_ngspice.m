function sim = run_ngspice(cfg)
% ==========================================================
% RUN NGSPICE
% Executa a simulação transitória do conversor.
% ==========================================================

    if nargin < 1 || isempty(cfg), cfg = struct(); end
    defaults.ngspiceExe = '/usr/bin/ngspice';
    defaults.verbose = false;
    fields = fieldnames(defaults);
    for k = 1:length(fields)
        name = fields{k};
        if ~isfield(cfg,name) || isempty(cfg.(name))
            cfg.(name) = defaults.(name);
        end
    end
    
    scriptPath = fileparts(mfilename('fullpath'));
    cirFile    = fullfile(scriptPath,'boost.cir');
    csvFile    = fullfile(scriptPath,'boost_response.csv');
    logFile    = fullfile(scriptPath,'ngspice.log');
    
    if ~isfile(cfg.ngspiceExe), error('Executável ngspice não encontrado: %s',cfg.ngspiceExe); end
    if ~isfile(cirFile), error('Arquivo boost.cir não encontrado: %s',cirFile); end
    if isfile(csvFile), delete(csvFile); end
    
    if cfg.verbose, fprintf('\nExecutando ngspice...\n'); end
    cmd = sprintf( ...
        'cd "%s" && env -u LD_LIBRARY_PATH "%s" -b -o "ngspice.log" "boost.cir"', ...
        scriptPath, cfg.ngspiceExe);
    [status,cmdout] = system(cmd);
    
    if status ~= 0
        logText = '';
        if isfile(logFile), logText = fileread(logFile); end
        error(['Falha na simulação ngspice.\n' ...
               'Código de saída: %d\n' ...
               'Saída do sistema:\n%s\n' ...
               'Log do ngspice:\n%s'], ...
               status,cmdout,logText);
    end
    
    if ~isfile(csvFile), error('Simulação finalizada, mas o CSV não foi encontrado.'); end
    
    if cfg.verbose, fprintf('Simulação ngspice concluída com sucesso.\n'); end
    if cfg.verbose, fprintf('Resultados: %s\n',csvFile); end

    sim = csvFile;
end