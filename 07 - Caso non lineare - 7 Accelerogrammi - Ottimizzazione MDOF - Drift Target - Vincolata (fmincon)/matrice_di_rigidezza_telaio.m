function [K_telaio] = matrice_di_rigidezza_telaio(b_sez_pilastri,h_sez_pilastri,E,h,Npiani,Npilastrate)
% INPUT:
% b_sez_pilastri  : Vettore delle basi delle sezioni rettangolari dei pilastri ai vari piani [m]
% h_sez_pilastri  : Vettore delle altezze delle sezioni rettangolari dei pilastri ai vari pianio [m]
% E               : Modulo di elasticità materiale c.a. [N/m^2]          
% h               : Altezza di ogni interpiano [m]
% Npiani          : Numero di piani presenti nella struttura [-]
% Npilastrate     : Numero di pilastrate verticali presenti nel telaio 2D  [-]


% OUTPUT:
% K_telaio : Matrice delle rigidezze Npiani x Npiani [N/m] ---> perchè assumo come DOF solo traslazioni dei piani



% Verifica INPUT:

if length(b_sez_pilastri)~=Npiani || length(h_sez_pilastri)~=Npiani
    error('La lunghezza dei vettori delle proprietà geometriche dei pilastri NON è coerente con il N° di piani !!!')
end



% Assemblaggio matrice K

J_pilastri = b_sez_pilastri .* h_sez_pilastri.^3 / 12;  % Momento inerzia sezione rettangolare pilastri ai vari piani [m^4]
K_pilastri = 12*E.*J_pilastri./(h.^3);                  % Rigidezza del singolo pilastro ai vari piani [N/m]
Kpiano = Npilastrate*K_pilastri;                        % Rigidezza di piano (pil. inf.) [N/m]
K_telaio = zeros(Npiani);           % Inizializzazione Matrice Kij
                                    % i = n°piano (n° del g.d.l. piano) - ATTENZIONE se i=1 è gdl. del 1° orizzontamento quello subito sopra suolo

for i = 1:Npiani
    if i == 1                                      % "==" verifica uguaglianza non assegna
       K_telaio(i,i) = K_telaio(i,i) + Kpiano(i);  % K11=Kpiano dopo in "if" sovrascrive
    else                                           % questo vale per i>1 e sovrascrive i valori
       K_telaio(i-1,i-1) = K_telaio(i-1,i-1) + Kpiano(i);
       K_telaio(i,i) = K_telaio(i,i) + Kpiano(i);          
       K_telaio(i,i-1) = K_telaio(i,i-1) - Kpiano(i);
       K_telaio(i-1,i) = K_telaio(i-1,i) - Kpiano(i);
    end
end