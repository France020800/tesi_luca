function [t_new,ag_new] = ricampiona_accelerogramma(file_txt,dt,T)

% RICAMPIONA_ACCELEROGRAMMA Ricampionamento lineare di un accelerogramma

% INPUT:
%   file_txt : Stringa con il nome del file txt contenente l'accelerogramma
%              Prima colonna = tempi [s]
%              Seconda colonna = accelerazioni [m/s^2]
%   dt       : Nuovo passo temporale desiderato (sottomultiplo del passo originale)
%   T        : Vettore colonna dei periodi forme modali [s]


% OUTPUT:
%   t_new    : Vettore dei tempi ricampionati
%   ag_new   : Accelerazioni ricampionate corrispondenti



% Carica accelerogramma
data = load(file_txt);                  % Legge il file .txt
t_orig = data(:,1);                     % Vettore dei tempi originali di campionamento
ag_orig = data(:,2);                    % Vettore delle accelerazioni originali di campionamento



% Rimuovo eventuali duplicati nei tempi
[t_orig, idx] = unique(t_orig, 'stable');
ag_orig = ag_orig(idx);



% Parametri originali
dt_orig = t_orig(2) - t_orig(1);   % Passo temporale originale campionamento
t_end = t_orig(end);               % Tempo finale originale (durata registrazione)



% Verifico che il dt in INPUT che voglio usare non sia superiore a quello di campionamento accelerogramma e che 
if dt>dt_orig
    error('dt = %g [s] deve essere minore o uguale al passo di campionamento originale accelerogramma che vale = %g [s]  \n',dt,dt_orig);
end



% Verifico che il dt in INPUT che voglio usare sia uguale o un sottomultiplo del dt_orig
tol = 1e-8;
n = dt_orig / dt;
if abs(n - round(n)) > tol
    error('dt = %g [s] non è un sottomultiplo di dt_orig = %g[s]  \n', dt, dt_orig);
else
    fprintf('dt = %g [s] inserito è un valore valido rispetto a dt_campionamento = %g [s] perchè dt ≤ dt_campionamento, inoltre è uguale o un suo sottomultiplo  \n',dt,dt_orig);
end



% Calcolo passo temporale critico per stabilità algoritmo differenze centrate
dt_crit=0.1*min(T);                % Valore critico chopra pag.164 dove Tn=periodo più piccolo forme modali dovrebbe essere T(end) ma per sicurezza si trova con min(T)




% Verifica che dt_new sia un sottomultiplo "accettabile" cioè sufficientemente piccolo per stabilità algoritmo diff. centrate
if dt>dt_crit                                   % Inizio un ciclo while cioè riduco passo dt_new finchè non è minore del dt_crit a quel punto esco ed sò che campionamento stabile per diff. centrate
   error('dt = %g [s] non rispetta il requisito minimo di stabilità per algoritmo diff. centrate dt ≤ dt_crit = %g [s]  \n',dt,dt_crit);
end



% Nuovo vettore tempi usando linspace
t_new = (0:dt:t_end)';                   % Vettore colonna dei tempi ricampionati



% Interpolazione lineare
ag_new = interp1(t_orig, ag_orig, t_new, 'linear');      % Vettore delle accelerazione ricampionate (interpolate linearmente) usando dt inserito da script                   

end