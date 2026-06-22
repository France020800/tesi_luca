function [Accelerazioni, Tempi, n_accelerogrammi] = carica_ricampiona_alloca_accelerogrammi(cartella, dt, T,fattore_scala)

% CARICA_ACCELEROGRAMMI - legge tutti i file .txt in una cartella, li ricampiona
% e li restituisce scalati. Permette di scegliere se plottare gli accelerogrammi.
%
% INPUT:
%   cartella       - percorso nomi cartelle nella cartella di lavoro della cartella dove prendere 
%                    i file .txt (es: 'ACCELEROGRAMMI REXEL' (nome unico se sono in una cartella 
%                    della cartella di lavoro) oppure 'REXEL/ACCELEROGRAMMI/...' (percorso se
%                    sono dentro una cartella di una cartella di lavoro gli segni il 
%                    percorso di ricerca con i nomi delle cratelle).
%                    ATTENZIONE: inserire nome fra VIRGOLETTE !!!
%   dt             - passo di integrazione [s]
%   T              - Vettori dei periodi delle forme modali [s]
%   fattore_scala  - Vettore (n_acc. x 1) fattori di scala degli accelerogrammi spettrocompatibili [-]
%   grafico        - scrivi 'plot_ON' o 'plot_OFF' fra VIRGOLETTE per visualizzare i grafici degli accelerogrammi
%                    Se poi vuoi oltre che a plottarli salvarli in una cartella
%                    apposita devi scrivere true nella riga 50 e specificare nelle righe dopo nome
%                    cartella di salvataggio e nome file di salvataggio
%
% OUTPUT:
%   Accelerazioni     - Vettore cell array con le accelerazioni ricampionate (Nt x 1)
%   Tempi             - Vettore cell array con i tempi ricampionati (Nt x1)
%   n_accelerogrammi  - Numero di accelerogrammi caricati


% 1. Trova tutti i file txt nella cartella
Accelerogrammi = dir(fullfile(cartella, '*.txt'));
n_accelerogrammi = length(Accelerogrammi);

% 2. Preallocazione dei vettori di cell array
Tempi = cell(n_accelerogrammi,1);
Accelerazioni = cell(n_accelerogrammi,1);

% 3. Caricamento accelerogrammi dalla cartella, ricampionamento rispetto al passo d'integrazione dt, allocazione vettore cell array
for k = 1:n_accelerogrammi
    file_name = fullfile(cartella, Accelerogrammi(k).name);
    
    % Ricampionamento accelerogramma (la tua funzione esistente)
    [Tempi{k}, Accelerazioni{k}] = ricampiona_accelerogramma(file_name, dt, T);

    % Scalo accelerazioni con fattori di scala forniti da REXEL
    Accelerazioni{k}=Accelerazioni{k}*fattore_scala(k);
    
end

end