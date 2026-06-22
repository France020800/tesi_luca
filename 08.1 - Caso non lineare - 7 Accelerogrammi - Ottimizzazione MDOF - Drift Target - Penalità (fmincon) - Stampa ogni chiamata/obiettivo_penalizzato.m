function f = obiettivo_penalizzato(x, c_ref, Drift_target, M, C, K, h, alpha_fv, Accelerazioni, r, dt, u_0, udot_0, w)

    c_fv = x * c_ref; %<---- MODIFICA (ricostruisco variabili reali)

    n_accelerogrammi = length(Accelerazioni);
    Npiani = length(c_fv);
    Drift_max = zeros(Npiani, n_accelerogrammi);

    parfor k = 1:n_accelerogrammi
        [~, ~, ~, ~, Drift, ~, ~] = differenze_centrate_caso_non_lineare( M, C, K, h, c_fv, alpha_fv, Accelerazioni{k}, r, dt, u_0, udot_0);
        
        Drift_max(:,k) = max(abs(Drift),[],2);
    end

    % Media sui Drift
    Drift_max_medio = mean(Drift_max,2);

    % Uso penalità per avere soft constraint (non più hard)
    violazione = (Drift_max_medio - Drift_target) ./ Drift_target;
    violazione = max(0, violazione);
    %penalita = sum(violazione.^2);
    penalita = max(violazione.^2);
    costo = sum(c_fv);
    f = costo + w * penalita;

    
    % Visualizzazione dei risultati della valutazione per chiamata fmincon
    penalita_stamp = nan(Npiani,1);
    penalita_stamp(1) = penalita;

    penalita_pesata_stamp = nan(Npiani,1);
    penalita_pesata_stamp(1) = w * penalita;

    fprintf('\nValutazione: \n');
    fprintf('\nPiano        c_fv            Drift            Violazione            Penalità           w * Penalità\n');
    fprintf('---------------------------------------------------------------------------------------------------\n')
    fprintf('%3d    %12.2f    %12.4f    %15.4f    %18.5f         %14.2f\n', [(1:Npiani)' c_fv Drift_max_medio violazione penalita_stamp penalita_pesata_stamp]');
    fprintf('\nCosto totale: %.2f\n\n', sum(c_fv));

end