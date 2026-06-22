function [C]=matrice_smorzamento_alla_Rayleigh(Npiani,Omega_crescente,xi,M,K)

% Questa funzione ha come obbiettivo quello di modellare lo smorzamento
% strutturale alla Rayleigh, attraverso le prime due forme modali (se esistono),
% individuando così i coefficienti alpha e beta e definendo la matrice C
% come una combinazione di K ed M.

% INPUT:
%      - Npiani: Scalare che indica n° di piani telaio
%      - Omega_crescente: Vettore delle pulsazioni in ordine crescente (se Npiani >= 2 ci interessano solo i primi due modi se esistono sennò se Npiani = 1 ci basta solo del 1°)
%      - xi: Vettore dello smorzamento assegnato alle forme modali (se Npiani >= 2 ci interessano solo i primi due modi se esistono sennò se Npiani = 1 ci basta solo del 1°)
%      - M : Matrice (Npiani x Npiani) delle masse  [kg]
%      - K : Matrice (Npiani x Npiani) delle rigidezze  [N/s]



% OUTPUT:
%       - C : Matrice (Npiani x Npiani) di smorzamento [kg/s]

numero_modi_selezionati = min(2, Npiani);                      % Se ho 2 g.d.l. o più seleziono i primi 2 modi, sennò ne considero 1 perchè 2 non esistono
w = Omega_crescente(1:numero_modi_selezionati);                % Definitisco vettore pulsazioni modi selezionati
xi_numero_modi_selezionati = xi(1:numero_modi_selezionati);    % Definisco vettore smorzamento relative alle forme modali selezionate

if numero_modi_selezionati == 1                                % Caso SDOF
    alpha = 2 * xi_numero_modi_selezionati(1) * w(1);
    beta  = 0;
else                                                           % Caso MDOF (costruisco sistema lineare 2x2 su prime 2 forme modali)
    A = [1./w, w];
    b = 2 * xi_numero_modi_selezionati;
    x = A\b;
    alpha = x(1);
    beta  = x(2);
end

C = alpha*M + beta*K;                                          % Assemblo matrice di smorzamento

disp('alpha del modello di Rayleigh [1/s]')
disp(alpha)
disp('beta del modello di Rayleigh [s]')
disp(beta)
disp('Matrice di smorzamento alla Rayleigh [Kg/s] o [N s/m]')
disp(C)