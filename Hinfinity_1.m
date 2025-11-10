clc;
clear;
close all;

%% Definicje G1, G2, funkcje wrażliwości
s = tf('s');

G1 = (s + 2) / ((s + 7)*(s + 9));  % Przypadek a
G2 = (s - 8) / ((s + 7)*(s + 9));  % Przypadek b

S1 = 1 / (1 + G1);
S2 = 1 / (1 + G2);

figure;
bode(G1, 'b', G2, 'r');
grid on;
legend('G1(s) = (s+2)/[(s+7)(s+9)]', 'G2(s) = (s-8)/[(s+7)(s+9)]');
title('Porównanie charakterystyk Bodego G1 i G2');
saveas(gcf, 'Bode_G1_G2.png');


figure;
bodemag(S1, 'b', S2, 'r');
grid on;
legend('S1(s) = 1 / (1 + G1(s))', 'S2(s) = 1 / (1 + G2(s))');
title('Porównanie amplitudowych charakterystyk funkcji wrażliwości');
saveas(gcf, 'Magnitude_Sensitivity.png');


%% Funkcje wagowe Ws, Wu, Wt
s = tf('s');
Ms = 3/2;
A = 0.02;
wb = 7;
MT = 2;
B=0.7;

Ws = (s/Ms + wb) / (s + A*wb);
Wu = (B*s) / (s + wb);
Wt = (MT*s + wb) / (MT*wb);

figure;
bodemag(Ws, 'b', Wu, 'r', Wt, 'g', {1e-2, 1e2});
legend('Ws', 'Wu', 'Wt');
title('Funkcje wagowe');
grid on;

saveas(gcf, 'funkcje_wagowe.png');

%% Przejście na GCP oraz minimalizacja
G1 = (s + 2) / ((s + 7)*(s + 9)); % Dla G2 najwygodniej po prostu zmienić z +2 na -8

P11 = [Ws;0;0];
P12 = [-Ws*G1;Wu;Wt*G1];
P21 = 1;
P22 = -G1;

P = [P11, P12;
     P21, P22];

P_min = minreal(P);
P_min;

[A, B, C, D] = ssdata(P_min);
B1 = B(:, 1);      % wejście w
B2 = B(:, 2);      % wejście u

C1 = C(1:3, :);    % wyjścia z
C2 = C(4, :);      % wyjście v

D11 = D(1:3, 1);   % z od w
D12 = D(1:3, 2);   % z od u
D21 = D(4, 1);     % v od w
D22 = D(4, 2);     % v od u

%% Sprawdzanie warunków syntezy

disp(['WARUNKI SYNTEZY:'])

% Stabilizowalność i wykrywalność

is_stabilizable = isstable(ss(A, B2, eye(size(A,1)), 0));
is_detectable = isstable(ss(A', C2', eye(size(A,1)), 0));
disp(['Stabilizowalność (A,B2): ', mat2str(is_stabilizable)])
disp(['Wykrywalność (C2,A): ', mat2str(is_detectable)])

% D12 i D21 muszą mieć pełny rząd
rank_D12 = rank(D12);
rank_D21 = rank(D21);

[m_D12, n_D12] = size(D12);
[m_D21, n_D21] = size(D21);

is_D12_full_col_rank = (rank_D12 == n_D12);
is_D21_full_row_rank = (rank_D21 == m_D21);

disp(['D12 pełny rząd kolumnowy: ', mat2str(is_D12_full_col_rank)])
disp(['D21 pełny rząd wierszowy: ', mat2str(is_D21_full_row_rank)])

% Sprawdzenie warunków pełnego rzędu (A3) i (A4)

omega_vals = logspace(-2, 3, 100); % Próbkowanie częstotliwości z szerokiego zakresu
n = size(A, 1);

is_A3_full_rank = true;
is_A4_full_rank = true;

for omega = omega_vals
    jwI_minus_A = 1i * omega * eye(n) - A;
    
    M_A3 = [jwI_minus_A, -B2;
            C1,         D12];
    M_A4 = [jwI_minus_A, -B1;
            C2,         D21];
    
    if rank(M_A3) < n
        is_A3_full_rank = false;
    end
    if rank(M_A4) < n
        is_A4_full_rank = false;
    end
end

disp(['✅ Warunek (A3) – pełny rząd dla wszystkich ω: ', mat2str(is_A3_full_rank)])
disp(['✅ Warunek (A4) – pełny rząd dla wszystkich ω: ', mat2str(is_A4_full_rank)])
 

% D22 = 0
if norm(D22, 'fro') == 0
    disp('✅ Warunek (A5) D22 = 0 – warunek spełniony.');
else
    warning('❌ Warunek (A5) D22 ≠ 0 – warunek NIE jest spełniony! Aktualna wartość:');
    disp(D22)
end

%% Rozwiązywanie CARE

% Parametry inicjalne
gamma = 0.4;
max_gamma = 101;
step = 0.01;

while gamma < max_gamma
    % KROK 1: Riccati X_inf
    A_hat = A - B2 * D12' * C1;
    C_tilde = sqrtm_eig(C1' * (eye(size(D12, 2)) - D12 * D12') * C1);
    Qx = C_tilde' * C_tilde;
    Rx = B2 * B2' - (1/gamma^2) * B1 * B1';

    try
        [X_inf, ~, ~] = care(A_hat, Rx, Qx);
        is_X_stable = all(real(eig(A_hat - Rx * X_inf')) < 0);
    catch
        is_X_stable = false;
    end

    % KROK 2: Riccati Y_inf
    A_bar = A - B1 * D21' * C2;
    B_bar = sqrtm_eig(B1 * (eye(size(D21,1)) - D21' * D21) * B1');
    Qy = B_bar * B_bar';
    Ry = C2' * C2 - (1/gamma^2) * C1' * C1;

    try
        [Y_inf, ~, ~] = care(A_bar, Qy, Ry);
        is_Y_stable = all(real(eig(A_bar - Ry * Y_inf)) < 0);
    catch
        is_Y_stable = false;
    end

    % KROK 3: Warunek spektralny
    if exist('X_inf', 'var') && exist('Y_inf', 'var')
        rho_XY = max(abs(eig(X_inf * Y_inf)));
        is_rho_ok = (rho_XY < gamma^2);
    else
        is_rho_ok = false;
    end

    % Czy wszystkie warunki są spełnione?
    if is_X_stable && is_Y_stable && is_rho_ok
        disp('✅ Wszystkie warunki spełnione dla gamma = ')
        disp(gamma)
        break;
    else
        gamma = gamma + step;
    end
end

if gamma >= max_gamma
    warning('❌ Nie udało się znaleźć gamma spełniającego warunki w zadanym zakresie.')
    disp(is_X_stable)
    disp(is_Y_stable)
    disp(is_rho_ok)
else
    disp(['Finalna wartość gamma: ', num2str(gamma)])
    disp(['ρ(X_inf * Y_inf) = ', num2str(rho_XY)])
end

%% Kontroler

Z_inf = Y_inf * (eye(size(Y_inf)) - (1/gamma^2) * X_inf * Y_inf);

CK1 = -(D12' * C1 + B1' * X_inf);

CK2 = -(C2 + (1/gamma^2) * D21 * B1' * X_inf);

BK1 = B1 * D21' - Z_inf * CK2';

BK2 = B2 - (1/gamma^2) * Z_inf * CK1';

AK = A + (1/gamma^2) * B1 * B1' * X_inf + BK2 * CK1 + BK1 * CK2;

A_Kc = AK;
B_Kc = [BK1, BK2];
C_Kc = [CK1; CK2];
D_Kc = [zeros(size(CK1,1), size(BK1,2)), eye(size(CK1,1));
        eye(size(CK2,1)), zeros(size(BK2,2))];

Kc = ss(A_Kc, B_Kc, C_Kc, D_Kc);

% Wybieramy prosty stabilny filtr
s = tf('s');
Q = 1 / (s + 3);  

norm_Q = norm(Q, inf);
disp(['||Q||_inf = ', num2str(norm_Q)]);

%% Porównanie funkcji wrażliwości amplitudowej

% Układ otwarty (tylko G1)
S_open = tf(1);  % brak sprzężenia zwrotnego

% Układ zamknięty bez kontrolera (feedback z 1)
S_nok = feedback(1, G1);  % S = 1 / (1 + G1)

% Układ zamknięty z kontrolerem K(s)
K = lft(Kc, Q);            % zbuduj końcowy kontroler K(s)
L = G1 * K;                % układ otwarty skompensowany (loop gain)
S = feedback(1, L);        % S = 1 / (1 + L)

% Wykres Bodego porównawczy
figure;
bodemag(S_open, 'k--', S_nok, 'r', S, 'b', {1e-2, 1e2});
legend('Open Loop (S=1)', 'Closed Loop without Controller', 'Closed Loop with Controller');
title('Porównanie funkcji wrażliwości amplitudowej');
grid on;

saveas(gcf, 'Sensitivity_Comparison.png');

function M_sqrt = sqrtm_eig(M)
    [V,D] = eig(M);
    % Pierwiastek z wartości własnych (przyjmujemy pierwiastek tylko z nieujemnych)
    D_sqrt = diag(sqrt(max(diag(D), 0)));
    % Rekonstrukcja macierzy pierwiastkowej
    M_sqrt = V * D_sqrt / V;
end

%% Porównanie z wynikami z gotowej funkcji hinfsyn

% Liczba sygnałów pomiarowych (y) i sterujących (u)
nmeas = 1; % liczba pomiarów (wyjść pomiarowych)
ncon = 1;  % liczba sygnałów sterujących (wejść sterujących)

% Wywołanie hinfsyn
try
    [K_hinf, CL_hinf, gamma_hinf] = hinfsyn(P_min, nmeas, ncon);
    
    % Zamknięcie pętli z kontrolerem z hinfsyn dla G1 i porównanie S
    L_hinf = G1 * K_hinf;
    S_hinf = feedback(1, L_hinf);
    
    % Już masz S z własnej implementacji pod nazwą S
    
    % Wykres porównawczy funkcji wrażliwości
    figure;
    bodemag(S, 'b', S_hinf, 'r--', {1e-2, 1e2});
    legend('S - własna implementacja', 'S - hinfsyn');
    title('Porównanie funkcji wrażliwości z hinfsyn');
    grid on;
    saveas(gcf, 'Sensitivity_Comparison_vs_hinfsyn.png');
    
    % Porównanie gamma
    disp(['Gamma (własna implementacja): ', num2str(gamma)]);
    disp(['Gamma (hinfsyn): ', num2str(gamma_hinf)]);
catch ME
    warning('Błąd podczas wywołania hinfsyn lub porównania wyników.');
    disp(ME.message);
end

% Obliczanie zapasów dla własnego kontrolera
[GM, PM, Wcg, Wcp] = margin(L);
fprintf('\nZapas wzmocnienia i fazy dla własnego kontrolera:\n');
fprintf('Gain Margin: %.2f dB przy %.3f rad/s\n', 20*log10(GM), Wcg);
fprintf('Phase Margin: %.2f stopni przy %.3f rad/s\n', PM, Wcp);

% Obliczanie zapasów dla kontrolera z hinfsyn
[GM_hinf, PM_hinf, Wcg_hinf, Wcp_hinf] = margin(L_hinf);
fprintf('\nZapas wzmocnienia i fazy dla kontrolera z hinfsyn:\n');
fprintf('Gain Margin: %.2f dB przy %.3f rad/s\n', 20*log10(GM_hinf), Wcg_hinf);
fprintf('Phase Margin: %.2f stopni przy %.3f rad/s\n', PM_hinf, Wcp_hinf);
