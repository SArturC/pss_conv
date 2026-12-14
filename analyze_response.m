function meas = analyze_response(csvFile, f_exc, cfg)
% ==========================================================
% Analyze Response
% Analisa os resultados da simulação transitória do conversor.
% ==========================================================
    if nargin < 3 || isempty(cfg), cfg = struct(); end
    defaults.verbose = false;
    fields = fieldnames(defaults);
    for k = 1:length(fields)
        name = fields{k};
        if ~isfield(cfg,name) || isempty(cfg.(name))
            cfg.(name) = defaults.(name);
        end
    end

    M = readmatrix(csvFile, "NumHeaderLines", 1);

    t     = M(:,1);
    vctrl = M(:,2);
    vout  = M(:,4);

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

    % Resultados
    meas.nu_Data = real(Ghat);

    % Convenção de fase do diagrama de Bode
    meas.phase = -rad2deg(angle(Ghat));

    meas.G = conj(Ghat);
end