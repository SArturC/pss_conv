function results = frequency_sweep(cfg)

    % Frequências de excitação
    f_sweep = cfg.frequencies;

    Nfreq = length(f_sweep);

    % Pré-alocação dos resultados
    results = table( ...
        'Size', [Nfreq 6], ...
        'VariableTypes', repmat({'double'},1,6), ...
        'VariableNames', { ...
            'Frequency_Hz', ...
            'IFP_TF', ...
            'IFP_LMI', ...
            'IFP_Sim', ...
            'Phase_TF_deg', ...
            'Phase_Sim_deg'});

    % Diretório principal
    if ~exist(cfg.outputDir,'dir')
        mkdir(cfg.outputDir);
    end

    % ============================================================
    % FREQUENCY SWEEP
    % ============================================================

    for k = 1:Nfreq

        f0 = f_sweep(k);

        fprintf('\n====================================\n');
        fprintf('Frequência %d/%d: %.2f Hz\n',k,Nfreq,f0);
        fprintf('====================================\n');

        % --------------------------------------------------------
        % 1. PREPARAÇÃO DA SIMULAÇÃO
        % --------------------------------------------------------

        caseData = prepare_exp(f0,cfg);

        % --------------------------------------------------------
        % 2. EXECUÇÃO DO NGSPICE
        % --------------------------------------------------------

        csvFile = run_ngspice(cfg);

        % --------------------------------------------------------
        % 3. ANÁLISE DOS RESULTADOS
        % --------------------------------------------------------

        meas = analyze_response(csvFile,f0,cfg);

        % --------------------------------------------------------
        % 4. ARMAZENAMENTO DOS RESULTADOS
        % --------------------------------------------------------

        results.Frequency_Hz(k) = f0;

        results.IFP_TF(k)  = caseData.nu_TF;
        results.IFP_LMI(k) = caseData.nu_LMI;
        results.IFP_Sim(k) = meas.nu_Data;

        results.Phase_TF_deg(k) = caseData.phase_TF;
        results.Phase_Sim_deg(k) = meas.phase;

        fprintf('IFP modelo      = %.4f\n',caseData.nu_TF);
        fprintf('IFP simulação   = %.4f\n',meas.nu_Data);

        fprintf('Fase modelo     = %.2f deg\n',caseData.phase_TF);
        fprintf('Fase simulação  = %.2f deg\n',meas.phase);

        % Salva resultados parciais
        writetable(results, ...
            fullfile(cfg.outputDir,'results_partial.csv'));

    end

    % ============================================================
    % SALVAMENTO FINAL
    % ============================================================

    writetable(results, ...
        fullfile(cfg.outputDir,'results.csv'));

    save(fullfile(cfg.outputDir,'results.mat'), ...
         'results','cfg');

    fprintf('\nFrequency sweep concluído!\n');

end