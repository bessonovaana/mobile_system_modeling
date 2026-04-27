rng(42); % Фиксация генератора для воспроизводимости перемежителя


MSG_LEN = 35;       % Длина сообщения (символов)
NB = 5;        % Количество лучей (Практика 6)
Tcp = 1/2;      % Доля циклического префикса
ARS = 9;        % Шаг опорных поднесущих
B = 10e6;     % Полоса сигнала, Гц
f0 = 2e9;      % Несущая частота, Гц
C_guard = 0.2;      % Параметр защитного интервала
SNR_dB  = 14;       % Отношение сигнал/шум для демонстрации
c = 3e8;      % Скорость света
Ts = 1/B;      % Длительность отсчёта

alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789 .';
fprintf('%d символов, модуляция QPSK, ARS=%d, Tcp=%.1f\n', MSG_LEN, ARS, Tcp);

%% 1. ЗНАКОВОЕ КОДИРОВАНИЕ (Практика 1)
st = 'HELLO WORLD TEST';
if length(st) > MSG_LEN, st = st(1:MSG_LEN); end
tx_bits = coder(st, alphabet);
fprintf('TX: исходных бит = %d (6 бит/символ)\n', length(tx_bits));


term_bits = [tx_bits, zeros(1, 6)];

%% 2. СВЁРТОЧНОЕ КОДИРОВАНИЕ (Практика 2)
sv_code = pom_c(term_bits);

%% 3. ПЕРЕМЕЖЕНИЕ (Практика 3)
[perm_b, pos] = peremej(sv_code);

%% 4. QPSK МОДУЛЯЦИЯ (Практика 4)
complex_bit = mapper(perm_b);

%% 5. OFDM МОДУЛЯЦИЯ (Практика 5)

[ofdm_s, N_fft, N_cp, N_z, freq_sym, p_idx, d_idx, active_all] = ofdm_modulator(complex_bit, ARS, C_guard, Tcp);
%% 6. МОДЕЛЬ КАНАЛА (Практика 6)
rx_signal = channel(ofdm_s, NB, B, f0, SNR_dB, c, Ts);

%% 7. OFDM ДЕМОДУЛЯЦИЯ + ЭКВАЛАЙЗЕР (Практика 7)
priem = dem_ofdm(rx_signal, N_cp, N_fft, N_z, p_idx, d_idx, active_all);

%% 8. ДЕМОДУЛЯЦИЯ И ДЕКОДИРОВАНИЕ
rx_bits = demapper(priem);                        % QPSK демодуляция
after_deperm = deperemej(rx_bits, pos);           % Деперемежение

after_deperm = after_deperm(1:end-6);             % Убираем биты терминирования
vi = dec_vit(after_deperm, length(tx_bits));      % Декодер Витерби

% Оценка BER (Практика 8)
err = sum(xor(tx_bits, vi));
fprintf('Ошибок: %d из %d | BER = %f\n', err, length(tx_bits), err/length(tx_bits));

% Знаковое декодирование
message = decod(vi, alphabet);
fprintf('Расшифровано: "%s"\n', message);

%% ГРАФИКИ (Практика 8)
figure('Name','Результаты OFDM (Вариант 1)','Position',[100 100 800 600]);
subplot(2,2,1); plot(abs(fft(ofdm_s)), 'b'); title('Спектр TX'); grid on; xlabel('Отсчёт');
subplot(2,2,2); plot(abs(fft(rx_signal)), 'r'); title('Спектр RX'); grid on; xlabel('Отсчёт');
subplot(2,2,3); scatter(real(complex_bit), imag(complex_bit),  'filled'); 
title('Созвездие TX'); grid on;
subplot(2,2,4); scatter(real(priem), imag(priem), 'filled'); 
title('Созвездие RX (после эквалайзера)'); grid on;

%% Функции модели
function bits = coder(st, alphabet)
    bits = [];
    for k = 1:length(st)
        idx = find(st(k) == alphabet, 1) - 1; % 0-based индекс (0..63)
        b = dec2bin(idx, 6) - '0';            % 6 бит на символ
        bits = [bits, b];
    end
end

function dec_s = decod(bits, alphabet)
    n = floor(length(bits)/6);
    dec_s = '';
    for k = 1:n
        b = bits((k-1)*6+1 : k*6);
        idx = sum(b .* (2.^(5:-1:0))) + 1;    % Преобразование в десятичное
        dec_s = [dec_s, alphabet(max(1, min(idx, length(alphabet))))];
    end
end

function out = pom_c(bits)
    % Полиномы [171, 133]oct, скорость 1/2
    G1 = [1 1 1 1 0 0 1]; G2 = [1 0 1 1 0 1 1];
    reg = zeros(1, 6);
    out = zeros(1, 2*length(bits));
    for k = 1:length(bits)
        shift = [bits(k), reg];
        out(2*k-1) = mod(sum(G1 .* shift), 2);
        out(2*k)   = mod(sum(G2 .* shift), 2);
        reg = shift(1:6);
    end
end

function dec_bits = dec_vit(in, orig_len)
    trellis = poly2trellis(7, [171 133]);
    tblen = 30; % Длина трассировки
    dec_bits = vitdec(in(:), trellis, tblen, 'trunc', 'hard');
    dec_bits = dec_bits(1:orig_len)';
end

function [perm_b, pos] = peremej(in)
    pos = randperm(length(in));
    perm_b = in(pos);
end

function out = deperemej(perm_b, pos)
    out = zeros(1, length(pos));
    out(pos) = perm_b(1:length(pos));
end

function symbols = mapper(in)
    % Строго по таблице Практики 4
    if mod(length(in), 2) ~= 0, in(end+1) = 0; end
    b = reshape(in, 2, []);
    I = (1 - 2*b(1,:)) * 0.707;
    Q = (1 - 2*b(2,:)) * 0.707;
    symbols = I + 1i*Q;
end

function bits = demapper(symbols)
    I = real(symbols); Q = imag(symbols);
    bI = (I <= 0); bQ = (Q <= 0);
    bits = zeros(1, length(symbols)*2);
    bits(1:2:end) = bI;
    bits(2:2:end) = bQ;
end

function rx = channel(tx, NB, B, f0, SNR_dB, c, Ts)
    L = length(tx);
    D = 10 + 490*rand(1, NB);           % Дистанции [10; 500] м
    D_min = min(D);
    tau = round((D - D_min) / (c * Ts));% Задержка (по формуле методички)
    G = c ./ (4 * pi * D * f0);         % Затухание
    
    max_tau = max(tau);
    rx_mp = zeros(1, L + max_tau);
    for k = 1:NB
        delayed = [zeros(1, tau(k)), tx, zeros(1, max_tau - tau(k))];
        rx_mp = rx_mp + G(k) * delayed;
    end
    rx_mp = rx_mp(1:L); % Обрезаем до исходной длины
    
    % АБГШ
    sig_pwr = mean(abs(rx_mp).^2);
    noise_pwr = sig_pwr / (10^(SNR_dB/10));
    noise = sqrt(noise_pwr/2) * (randn(1,L) + 1i*randn(1,L));
    rx = rx_mp + noise;
end

function out = dem_ofdm(rx, N_cp, N_fft, N_z, p_idx, d_idx, active_all)
    without_cp = rx(N_cp+1:end);
   
    spectrum = fft(without_cp, N_fft);

    Rrx = spectrum(p_idx);
    Rtx = (0.707 + 0.707i) * ones(1, length(p_idx));
    H = Rrx ./ Rtx;
    

    H_full = interp1(p_idx, H, active_all, 'linear', 'extrap');
    
  
    C_eq_active = spectrum(active_all) ./ H_full;
 
    C_eq_full = zeros(1, N_fft);
    C_eq_full(active_all) = C_eq_active;
    
    out = C_eq_full(d_idx);
end
function[ofdm_s, N_fft, N_cp, N_z, freq_sym, p_idx, d_idx, active_all] = ofdm_modulator(complex_bit, ARS, C_guard, Tcp)

    % Расчет параметров
    N_qpsk = length(complex_bit);
    N_rs   = floor(N_qpsk / ARS); 
    pilot_pos_active = 1:ARS:(N_rs * ARS);
    pilots = (0.707 + 0.707i) * ones(1, N_rs);       
    N_z    = round(C_guard * (N_qpsk + N_rs));
    N_fft  = N_qpsk + N_rs + 2 * N_z;  
    N_cp   = round(N_fft * Tcp);                     

    % Сборка частотного символа
    freq_sym = zeros(1, N_fft);
    offset   = N_z + 1;
    p_idx    = offset + pilot_pos_active - 1;     
    freq_sym(p_idx) = pilots;                     
    active_all = setdiff(1:N_fft, [1:N_z, N_fft-N_z+1:N_fft]);
    d_idx      = setdiff(active_all, p_idx);          
    freq_sym(d_idx) = complex_bit;                   

    % Обратное БПФ + Циклический префикс
    time_sym = ifft(freq_sym, N_fft);
    cp       = time_sym(end-N_cp+1:end);
    ofdm_s   = [cp, time_sym];
end