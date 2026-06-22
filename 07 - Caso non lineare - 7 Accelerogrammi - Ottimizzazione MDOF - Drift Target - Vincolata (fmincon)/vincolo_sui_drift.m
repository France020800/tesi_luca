function [c, ceq] = vincolo_sui_drift(c_fv, Drift_target, M, C, K, h, alpha_fv, Accelerazioni, r, dt, u_0, udot_0)

    n_accelerogrammi = length(Accelerazioni);
    Npiani=size(M,1);
    Drift_max_accelerogramma=zeros(Npiani,n_accelerogrammi);    % INIZIALIZZO una matrice (Npiani x n°accelerogrammi) di cui tutte le colonne rappresentano i drift massimi per i relativi acceleroggrammi
    
    tic
    parfor k = 1:n_accelerogrammi    %<-- Ciclo for normale ma con prefisso 'par' significa che uso parallizzazioni uso tutti i core della CPU calcola prima

        % CHIAMI DIRETTAMENTE IL TUO INTEGRATORE
        [~, ~, ~, ~, Drift, ~, ~] = differenze_centrate_caso_non_lineare( M, C, K, h, c_fv, alpha_fv, Accelerazioni{k}, r, dt, u_0, udot_0);

        % drift massimo per accelerogramma k
        Drift_max_accelerogramma(:,k)=max(abs(Drift),[],2);   % Una matrice (Npiani x n°accelerogrammi) di cui tutte le colonne rappresentano i drift massimi per i relativi acceleroggrammi

    end
    toc
    
    % media sui 7 accelerogrammi
    Drift_max_medio = mean(Drift_max_accelerogramma,2);     % <--- Non c'è bisogno di inizializzarlo perchè è un vettore (Npianix1)

    % Definizione dei vincoli di disuguaglianza ed uguaglianza che useremo nell'ottimizzazione
    c = Drift_max_medio - Drift_target;    % <-- Vincolo di disuguaglianza c ≤ 0
    ceq = [];                              % <-- Nessun vincolo di uguaglianza cioè =0
    

    % Visualizzazione stato della valutazione fminunc stampato nel comand window per capire cosa fa funzione
    fprintf('\n\nValutazione: \n');
    fprintf('\nPiano      c_fv           Drift\n');
    fprintf('-------------------------------\n');
    fprintf('%3d    %10.2f    %10.4f\n', [(1:Npiani)' c_fv Drift_max_medio]');
    fprintf('\nCosto totale: %.2f\n\n', sum(c_fv));
end