function [u, udot, uddot, t, Drift, vrel_save, F_fv_save] = newmark_caso_non_lineare(M,C,K,h,c_fv,alpha_fv,ag,r,dt,u0,udot0)

%% Parametri Newmark
beta  = 1/4;
gamma = 1/2;

n  = size(M,1);
nt = length(ag);
t  = (0:nt-1)'*dt;

%% Preallocazioni
u     = zeros(n,nt);
udot  = zeros(n,nt);
uddot = zeros(n,nt);
vrel_save = zeros(n,nt);
F_fv_save = zeros(n,nt);

%% Condizioni iniziali
u(:,1)    = u0;
udot(:,1) = udot0;

% forza iniziale
F_fv0 = zeros(n,1);

% dissipatore 1
vrel = udot0(1);
F = c_fv(1)*abs(vrel)^alpha_fv(1)*sign(vrel);
F_fv0(1) = F_fv0(1) + F;

for j=2:n
    vrel = udot0(j) - udot0(j-1);
    F = c_fv(j)*abs(vrel)^alpha_fv(j)*sign(vrel);
    F_fv0(j)   = F_fv0(j)   + F;
    F_fv0(j-1) = F_fv0(j-1) - F;
end

P0 = -M*r*ag(1);
uddot(:,1) = M \ (P0 - C*udot(:,1) - K*u(:,1) - F_fv0);

%% Costanti
a0 = 1/(beta*dt^2);
a1 = gamma/(beta*dt);

%% Loop temporale
for i = 1:nt-1
    
    P = -M*r*ag(i+1);
    
    % predittori
    u_pred = u(:,i) + dt*udot(:,i) + dt^2*(0.5 - beta)*uddot(:,i);
    v_pred = udot(:,i) + dt*(1 - gamma)*uddot(:,i);
    
    % inizializzazione
    u_iter = u_pred;
    
    for it = 1:50
        
        % aggiornamento cinematico
        a_iter = a0*(u_iter - u_pred);
        v_iter = v_pred + gamma*dt*a_iter;
        
        %% =========================
        %% FVD (IDENTICO ALLA TUA LOGICA)
        %% =========================
        
        F_fv = zeros(n,1);
        v_temp = zeros(n,1);
        
        % primo piano
        v_temp(1) = v_iter(1);
        F = c_fv(1)*abs(v_temp(1))^alpha_fv(1)*sign(v_temp(1));
        F_fv(1) = F_fv(1) + F;
        
        % salva
        vrel_save(1,i+1) = v_temp(1);
        F_fv_save(1,i+1) = F;
        
        for j=2:n
            v_temp(j) = v_iter(j) - v_iter(j-1);
            
            F = c_fv(j)*abs(v_temp(j))^alpha_fv(j)*sign(v_temp(j));
            
            F_fv(j)   = F_fv(j)   + F;
            F_fv(j-1) = F_fv(j-1) - F;
            
            % salva come fai tu
            vrel_save(j,i+1) = v_temp(j);
            F_fv_save(j,i+1) = F;
        end
        
        %% residuo corretto
        R = M*a_iter + C*v_iter + K*u_iter + F_fv - P;
        
        if norm(R) < 1e-8
            break
        end
        
        %% tangente corretta
        K_fv = zeros(n);
        
        for j=1:n
            
            vj = v_temp(j);
            vabs = max(abs(vj),1e-8);
            
            d = c_fv(j)*alpha_fv(j)*vabs^(alpha_fv(j)-1);
            k_loc = d * (gamma/(beta*dt));
            
            if j==1
                K_fv(1,1) = K_fv(1,1) + k_loc;
            else
                K_fv(j,j)     = K_fv(j,j)     + k_loc;
                K_fv(j-1,j-1) = K_fv(j-1,j-1) + k_loc;
                
                K_fv(j,j-1)   = K_fv(j,j-1)   - k_loc;
                K_fv(j-1,j)   = K_fv(j-1,j)   - k_loc;
            end
        end
        
        K_eff = K + a1*C + a0*M + K_fv;
        
        du = -K_eff \ R;
        u_iter = u_iter + du;
        
    end
    
    %% update finale
    u(:,i+1) = u_iter;
    uddot(:,i+1) = a0*(u(:,i+1) - u_pred);
    udot(:,i+1)  = v_pred + gamma*dt*uddot(:,i+1);
    
end

%% Drift (identico al tuo)
Drift = zeros(n,nt);
for j=1:nt
    for i=1:n
        if i==1
            Drift(i,j) = u(i,j)/h;
        else
            Drift(i,j) = (u(i,j)-u(i-1,j))/h;
        end
    end
end

end