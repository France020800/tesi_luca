function [Omega_crescente,Phi_normalizzata,T,f,P,Epsilon]=analisi_modale(M,K,r)

% La function esegue l'analasi modale classica (quindi trascurando lo smorzamento)
% basandosi quindi esclusivamente sul problema ad autovalori ed autovettori
% delle matrici M e K.

% OSSERVAZIONE: I 'disp' nella function scrivono messaggi nel comand window
%               anche se di fatto quella variabile non è negli OUTPUT della
%               function. Questo mi serve per verificare nello script che i
%               valori funzionino come mi aspetto. Negli output inserisco
%               solo le variabili che mi possono servire in futuro nello
%               script, le variabili intermedie e quelle di controllo no.

% INPUT:
%        - M : Matrice (Npiani x Npiani) delle masse  [kg]
%        - K : Matrice (Npiani x Npiani) delle rigidezze  [N/m]
%        - r : Vettore (Npiani x 1) di trascinamento (proiezione azione sisma su g.d.l.)  [-] 

%  OUTPUT:
%        - Omega_crescente : Vettore (Npiani x 1) delle pulsazioni ordinate in ordine crescente per numerare i modi  [1/s]
%        - Phi_normalizzata : Matrice (Npiani x Npiani) delle forme modali normalizzate rispetto alla matrice delle masse M  [m/(kg^0.5)]
%        - T : Vettore (Npiani x 1) dei periodi delle forme modali normalizzate e  ordinate  [s]
%        - f : Vettore (Npiani x 1) delle frequenze delle forme modali normalizzate e ordinate  [1/s]
%        - P : Vettore (Npiani x 1) dei coeff. di partecipazione delle forme modali normalizzate e ordinate  [kg^0.5]
%        - Epsilon: Vettore (Npiani x 1) dei coeff. di massa partecipante delle forme modali normalizzate e ordinate  [-]


% 0. Grandezze che descrivono il sistema ricavabili dagli input
Npiani=length(r);

% 1. Risoluzione problema agli autovalori su M e K 

[Phi,Lambda]=eig(K,M);        % Risolvo problema agli autovalori dove:
                              % Lambda - Matrice diagonale con autovalori (pulsazioni^2)
                              % Phi - Matrice autovettori (forme modali)

disp('matrice Lambda diagonale degli autovalori = pulsazioni^2 sulla diagonale NON ORDINATI [1/s^2]');         
disp(Lambda);
disp('matrice delle forme modali NON ORDINATE e NON NORMALIZZATE [m]');         
disp(Phi);


% 2. Ordino i modi per la numerazione ordinandoli come da convenzione con le pulsazioni in ordine crescente

Omega = zeros(Npiani,1);              % Inizializzazione vettore colonna pulsazioni
for i=1:Npiani
    Omega(i,1) = sqrt(Lambda(i,i));   % Pulsazioni naturali sono la radice quadrata autovalori
end
[Omega_crescente,indici_ordinati] = sort(Omega);      % Ordino pulsazioni in ordine crescente (convenzione) e prendo vettore indici dopo ordinazione (esempio [3 4 2 1] vuol dire che 3° valore diventa il 1° e ...)
disp('Vettore delle pulsazioni delle forme modali ordinate in ordine crescente  [1/s]')
disp(Omega_crescente);
Phi_riordinata=Phi(:,indici_ordinati);                  % Questo fa si che se cambio ordine degli autovalori (pulsazione=autovalore^0.5) 
                                                        % allora modifico anche ordine dell'autovettore corrispondente (colonne matrice Phi)                              


% 3. Normalizzazione delle forme modali rispetto alla matrice delle masse M

Phi_normalizzata = Phi_riordinata;                      % Inizializzo matrice phi riordinata in base alle pulsazioni crescenti per normalizzarla rispetto alle masse modali
for i = 1:Npiani
    mi = Phi_riordinata(:,i)' * M * Phi_riordinata(:,i);       % Massa modale
    Phi_normalizzata(:,i) = Phi_riordinata(:,i) / sqrt(mi);
end
disp('matrice delle forme modali normalizzate rispetto alla matrice M [m/(kg^0.5)]');
disp(Phi_normalizzata);
disp('Matrice identità come riprova della corretta normalizzazione = Phi_norm_trasp x M x Phi_norm')
Id=Phi_normalizzata'*M*Phi_normalizzata;  % Verifico di aver normalizzato bene
disp(Id);



% 4. Calcolo delle caratteristiche dinamiche per ogni forma modale (modo)

T=2*pi./Omega_crescente;              % Periodo forma modale (ATTENZIONE serve il punto per ripetere a tutti componenti vettore)
disp('Vettore dei periodi forme modali [s]');
disp(T);
f=1./T;                               % Frequenza inverso del periodo attenzione
disp('Vettore delle frequenze forme modali [Hz = 1/s]');
disp(f);



% 5. Calcolo dei parametri modali (quanto ogni modo partecipa alla descrizione complessiva del moto strutturale)

P=-Phi_normalizzata'*M*r;             % Vettore dei coeff. di partecipazione modale
disp('Vettore dei coeff. di partecipazione modale   [Kg^0.5]');
disp(P);
M_totale_struttura=sum(P.^2);         % Massa totale della struttura
Epsilon=P.^2/M_totale_struttura;      % Vettore dei coeff. di massa partecipante
disp('Vettore dei coeff. di massa partecipante   [-]');
disp(Epsilon);