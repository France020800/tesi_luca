function [u, udot, uddot, t, Drift, vrel_save, F_fv_save] = differenze_centrate_caso_non_lineare(M, C, K, h, c_fv, alpha_fv, ag, r, dt, u_0, udot_0)

% DIFFERENZE_CENTRATE_CASO_NON_LINEARE
% Integrazione nel tempo mediante metodo alle differenze centrate (Chopra)
% Sistema non lineare con dissipatori fluido-viscosi interpiano
%
% INPUT:
%   M, C, K    : Matrici struttura (n x n)
%   h          : Scalare altezza interpiano [m]
%   c_fv       : Vettore delle costanti dissipatori (n x 1)
%   alpha_fv   : Vettore degli esponenti dissipatori (n x 1)
%   ag         : Vettore contenente le accelerazioni dell'accelerogramma (nt x 1)
%   r          : Vettore di trascinamento proiezione sisma sui gdl (n x 1)  [-]
%   dt         : Scalare del passo temporale di integrazione (e di campionamento accelerogramma) [s]
%   u_0        : Vettore (n x 1) delle condizioni iniziali di spostamento [m]
%   udot_0     : Vettore (n x 1) delle condizioni iniziali di velocità [m/s]
%
% OUTPUT:
%   u, udot, uddot : Metrice (n x nt) degli spostamenti [m] , velocità [m/s] e accelerazioni [m/s^2]
%   t              : Vettore (nt x 1) dei tempi [s]
%   Drift          : Matrice (n x nt) dei drift ratio adimensionalizzato [-]
%   vrel_save      : Matrice (n x nt) delle velocità relative d'interpiano [m/s] <---- ATTENZIONE: sono quelle usate durante il ciclo for per
%                                                                                      calcolare F_fv di fatto sono un pò diverse da quelle che si otterrebero
%                                                                                      se si facesse la differenza fra le velocità ai vari piani con le
%                                                                                      velocità post processing cioè con le udot come vrel=udot(i)-udot(i-1) non sarebbe corretto perchè queste sono ottenute appunto nel
%                                                                                      post processing mentre queste sono ottenute con u_minus durante il
%                                                                                      ciclo, e sono proprio quelle usate per calcolare F_fv nel ciclo. Se si
%                                                                                      usasse le velocità relative calcolate con gli udot, si troverebbero
%                                                                                      valori discordi.
%   F_fv_save      : Matrice (n x nt) delle forze generate nei dispositivi ai vari piani nei vari istanti [N] <---- ATTENZIONE: Se vedrai che nel
%                                                                                                                               workspace la variabile F_fv_save in posizione 1 ha una valore > 0 è
%                                                                                                                               perchè in realtà le velocità non sono sfasate di dt/2 e quindi quello
%                                                                                                                               non sarebbe il valore a dt=0 quando lo spostamento u=0 ma sfasato di
%                                                                                                                               dt/2 se dt sufficientemente piccolo questo sfasamento è trascurabile,
%                                                                                                                               per questo si lascia così.


% -----------------------------
% 1.0 INIZIO DEL CALCOLO SECONDO CHOPRA
% -----------------------------
n  = size(M,1);          % n gradi di libertà
nt = length(ag);         % numero passi temporali
t  = (0:nt-1)'*dt;       % vettore dei tempi


% -----------------------------
% PREALLOCAZIONE
% -----------------------------
u     = zeros(n,nt);
udot  = zeros(n,nt);
uddot = zeros(n,nt);
vrel_save = zeros(n,nt);
F_fv_save = zeros(n,nt);



% -----------------------------
% 1.1 CONDIZIONI INIZIALI -->fs0
% -----------------------------
u(:,1)    = u_0;
udot(:,1) = udot_0;

% Forza interna iniziale : fS0 ( fS = k*u + F_fv )
fS0   = K*u(:,1);       % forza elastica iniziale
F_fv0 = zeros(n,1);     % forza dissipatore iniziale

% Dissipatore tra piano 1 e terra (terra ferma)
vrel = udot_0(1);
F = c_fv(1) * abs(vrel)^alpha_fv(1) * sign(vrel);
F_fv0(1) = F_fv0(1) + F;

% Dissipatori interpiano
for j = 2:n
    vrel = udot_0(j) - udot_0(j-1);
    F = c_fv(j)*abs(vrel)^alpha_fv(j)*sign(vrel);
    F_fv0(j)   = F_fv0(j)   + F;
    F_fv0(j-1) = F_fv0(j-1) - F;
end

fS0 = fS0 + F_fv0;      % forza interna totale iniziale

% -----------------------------
% 1.2 ACCELERAZIONE INIZIALE
% -----------------------------
P0 = -M*r*ag(1);
uddot(:,1) = M \ (P0 - C*udot(:,1) - fS0);

% ----------------------------------------------------
% 1.3 SCELTA DEL TEMPO INTEGRAZIONE ---> vedi dt input
% ----------------------------------------------------

% -----------------------------
% 1.4 SPOSTAMENTO FITTIZIO u(-dt)
% -----------------------------
u_minus = u(:,1) - dt*udot(:,1) + 0.5*dt^2*uddot(:,1);

% -----------------------------
% 1.5 - 1.6 COEFFICIENTI DI CHOPRA
% -----------------------------
Khat = M/dt^2 + C/(2*dt);
a    = M/dt^2 - C/(2*dt);
b    = -2*M/dt^2;

% -----------------------------
% 2.0 CICLO TEMPORALE
% -----------------------------
for i = 1:nt-1            % pedice "i" indica il passo temporale

    % 2.1 Forza sismica
    p = -M*r*ag(i);

    % -----------------------------
    % FORZE INTERNE TOTALI fS  ( fS = k*u + F_fv ) --> lineare elast. + non lineare dissipativa
    % -----------------------------
    fS   = K*u(:,i);
    F_fv = zeros(n,1);

    % Dissipatore fra 1° piano - terra
    vrel = (u(1,i) - u_minus(1)) / dt;                   % <--- Velocità relativa calcolata con differenze all'indietro perchè non conosco il passo successivo
                                                         %     (quindi leggermente sfasate perchè centrate in dt/2 ma se dt piccolo trascurabile)
    F = c_fv(1) * abs(vrel)^alpha_fv(1) * sign(vrel);
    F_fv(1) = F_fv(1) + F;

        % SALVATAGGIO VELOCITÀ RELATIVE (1° piano)<------- Si salvano per andare a comporre le colonne di output della v_rel_save 
        %                                                  ed F_fv_save matrici in uscita poiché ad ogni ciclo tali parametri sono riazzerati
        vrel_save(1,i) = vrel;    % <---- SALVATAGGIO per salvare le velocità relative che nascono al piano j all'istante i
        F_fv_save(1,i) = F;       % <---- SALVATAGGIO per salvare le forze che nascono nei dispositivi dalle v_rel al piano j all'istante i
     


    % Dissipatori interpiano
    for j = 2:n          % pedice "j" indica piano considerato
        vrel = ((u(j,i) - u(j-1,i)) - (u_minus(j) - u_minus(j-1))) / dt;   % <--- Velocità relativa calcolata con differenze all'indietro perchè non conosco il passo successivo
                                                                           %     (quindi leggermente sfasate perchè centrate in dt/2 ma se dt piccolo trascurabile)
        F = c_fv(j) * abs(vrel)^alpha_fv(j) * sign(vrel);   % <--- Forza effettiva che nasce nel dissipatore al piano j all'istante i
        F_fv(j)   = F_fv(j) + F;                            % <--- Forza che nasce da equilibrio strutturale ma che tiene conto degli effetti di più dissipatori al piano j
        F_fv(j-1) = F_fv(j-1) - F;                          % <--- Forza che nasce da equilibrio strutturale ma che tiene conto degli effetti di più dissipatori al piano j

        % SALVATAGGIO VELOCITÀ RELATIVE (oltre 1° piano)<------- Si salvano per andare a comporre le colonne di output della v_rel_save 
        %                                                        ed F_fv_save matrici in uscita poiché ad ogni ciclo tali parametri sono riazzerati
        vrel_save(j,i) = vrel;   % <---- SALVATAGGIO per salvare le velocità relative che nascono al piano j all'istante i
        F_fv_save(j,i) = F;      % <---- SALVATAGGIO per salvare le forze che nascono nei dispositivi dalle v_rel 
                                 %       (si salvano queste e non le F_fv(j) e F_fv(j-1) con +/-F perchè quelle  
                                 %       nascono da equilibrio dinamico, e si calcolano nell'integratore
                                 %       per risolvere struttura ma a noi interessano quelle che nascono nel
                                 %       dispositivo al piano j all'istante i per quella v_rel cioè le F!)
    end

    fS = fS + F_fv;

    % -----------------------------
    % 2.2 RISOLUZIONE SISTEMA
    % -----------------------------
    phat = p - a*u_minus - b*u(:,i) - fS;
    u(:,i+1) = Khat \ phat;


    % -------------------------------------------------------------------------------------------------------------
    % 2.3 AGGIORNO STATO u_minus cioè lo stato della per il prossimo passo per calcolare fs al passo successivo i+1
    % -------------------------------------------------------------------------------------------------------------
    u_minus = u(:,i);          %Così facendo u(i-1) diventa u(i) per prossimo step
end

% -----------------------------
% 2.4 POST-PROCESS : velocità e accelerazioni centrali
% -----------------------------

% Velocità e accelerazioni tempi intermedi
for i = 2:nt-1
    udot(:,i)  = (u(:,i+1) - u(:,i-1))/(2*dt);
    uddot(:,i) = (u(:,i+1) - 2*u(:,i) + u(:,i-1))/dt^2;
end

% Prime e ultime velocità e accelerazioni
udot(:,1)  = udot_0;
udot(:,nt) = (u(:,nt) - u(:,nt-1))/dt;
uddot(:,1) = uddot(:,1);
uddot(:,nt)= (u(:,nt) - 2*u(:,nt-1) + u(:,nt-2))/dt^2;



% -----------------------------
% DRIFT : Calcolo della matrice contenente i drift di piano
% -----------------------------
Drift = zeros(n, nt);                             % Preallocazione della matrice dei drift (righe = una per ogni gdl. - colonne = una per ogni istante di tempo)
for j=1:nt                                        % j indica tutti gli istanti temporali
    for i = 1:n                                   % i indica i gradi di liberta
        if i == 1
            Drift(i,j) = u(i,j)/h;                 % primo piano calcolo drift rispetto al suolo che ha spostamento u_0(1) = 0 che si omette per semplicità
        else
            Drift(i,j) = (u(i,j) - u(i-1,j))/h;   % dal secondo piano in poi lo trovo come differenza fra spost. piani
        end
    end
end

end