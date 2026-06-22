% OTTIMIZZATORE DI TELAI 2D SHEAR-TYPE - CASO NON LINEARE CON DISPOSITIVI A TUTTI I PIANI - CARICATO DA 7 ACCELEROGRAMMI

clc;clear

% INPUT del problema:

Npilastrate = 8;                   % n° pilastrate telaio
Npiani = 10;                      % n° piani telaio
E = 30e9;                        % Modulo Young materiale [N/m^2]
b_sez_pilastri=[1;1;0.95;0.95;0.7;0.7;0.55;0.45;0.45;0.3];     % Vettore contenente la base della sez. rettangolare dei pilastri ad ogni piano [m]
h_sez_pilastri=[0.6;0.6;0.5;0.5;0.5;0.5;0.4;0.4;0.4;0.3];      % Vettore contenente l'altezza della sez. rettangolare dei pilastri ad ogni piano [m]
h = 3.5;                         % Altezza singolo pilastro interpiano [m]
L = 5;                           % Lunghezza singola trave (distanza fra i pilastri) [m]
Mpiano = [265489.30;261029.56;256569.83;252110.09;247650.36;243012.23;236946.99;235519.88;232308.87;125840.98];  % Massa di piano [kg]
xi = 0.02 * ones(Npiani,1);      % Smorzamenti modali assegnati
dt = 0.0001;                     % Definizione del passo temporale per l'integrazione in [s]
u_0 = zeros(Npiani,1);           % Condizioni iniziali = Vettore spostamento iniziale in corrisp. dei g.d.l.
udot_0 = zeros(Npiani,1);        % Condizioni iniziali = Vettore velocità iniziale in corrisp. dei g.d.l.
r = ones(Npiani,1);              % Vettore di trascinamento del sisma
alpha_fv = 0.15*ones(Npiani,1);  % Vettore INIZIALE (Npiani x 1) esponenti comportamento fluido-viscosi che racchiude le non linearità
fattore_scala=[0.949;2.218;0.926;2.278;2.209;1.814;3.386];   % Vettore (n_acc. x 1) contenente fattori scala accelerogrammi REXEL se invece ARTIFICIALI metti tutti 1 NON vanno scalati



% Definizione matrice di Rigidezza Kij

[K] = matrice_di_rigidezza_telaio(b_sez_pilastri,h_sez_pilastri,E,h,Npiani,Npilastrate);
disp('Matrice delle Rigidezze [N/m]');
disp(K);



% Definizione matrice delle Masse Mij

M = diag(Mpiano);       % Matrice delle masse concentrate [Kg]
disp('Matrice delle Masse [Kg]');
disp(M);



% Analisi modale della struttura

[Omega_crescente,Phi_normalizzata,T,f,P,Epsilon]=analisi_modale(M,K,r);



% Rappresentazione grafica delle forme modali calcolate

scale=1;                              % Fattore di scala per rappresentare meglio grafici forme modali
grafico_forme_modali(Phi_normalizzata, h, L, Npiani, Npilastrate, scale, true);



% Definizione matrice di Smorzamento alla Rayleigh della struttura

[C]=matrice_smorzamento_alla_Rayleigh(Npiani,Omega_crescente,xi,M,K);



% CARICAMENTO files .txt accelerogrammi definendo il percorso alla cartella e RICAMPIONAMENTO

[Accelerazioni, Tempi, n_accelerogrammi] = carica_ricampiona_alloca_accelerogrammi('7 ACCELEROGRAMMI SLV - NATURALI', dt, T, fattore_scala);
 for k = 1:n_accelerogrammi                        % Ciclo per plottare tutti gli accelerogramma  
    figure                                         % Grafico accelerogramma 
    plot(Tempi{k},Accelerazioni{k},'r');           % Devi plottare cioè i vettori dei tempi e accelerazioni dell'accelerogramma k ricampionato
    title(['Accelerogramma n° ', num2str(k)])
    xlabel('Tempo [s]');
    ylabel('Accelerazione [m/s^2]');
    grid on
 end



% ========================
% PARAMETRI OTTIMIZZAZIONE
% ========================
Drift_target = 0.005 * ones(Npiani,1);   % <-- leggermente rilassato
w = 1e8;                                % Peso della penalizzazione
c_ref = 10000;                           % <---- MODIFICA (scala di riferimento)
%c_iniziale = 10000 * ones(Npiani,1);     % Costanti iniziali
c_iniziale = [10;10;10;10;10;10;460000;490000;10;430000];
lb = zeros(Npiani,1);
ub = 600000 * ones(Npiani,1);
x_iniziale = c_iniziale / c_ref;         % <---- MODIFICA cambio variabile per scalare ed aiutare fmincon nella ricerca
lb_x = lb / c_ref;                       % <---- MODIFICA
ub_x = ub / c_ref;                       % <---- MODIFICA

% ========================
% FUNZIONE OBIETTIVO
% ========================
obiettivo = @(x) obiettivo_penalizzato(x, c_ref, Drift_target, M, C, K, h, alpha_fv, Accelerazioni, r, dt, u_0, udot_0, w); %<---- MODIFICA


% ========================
% OTTIMIZZAZIONE
% ========================
options = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter', ...
    'MaxFunctionEvaluations',3000, ...
    'UseParallel',true);
tic
[x_opt, fval] = fmincon(obiettivo, x_iniziale, [], [], [], [], lb_x, ub_x, [], options); %<---- MODIFICA
toc

c_opt = x_opt * c_ref; %<---- MODIFICA torno dal valore scalato di x a c_opt
disp('c_fv ottimi:');
disp(c_opt);

disp('Valore funzione obiettivo:');
disp(fval);