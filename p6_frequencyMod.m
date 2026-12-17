clear; clc; close all;
load('variables.mat');

% normalise filtered audio amplitude
m_orig = x_filt / max(abs(x_filt));
fm_max = fc; % message bandwidth = 4 kHz

% oarameters
Fc = 100e3;      % carrier freq = 100 kHz
Fs = 5 * Fc;     % sampling freq= 500 kHz

% resample audio from original to Fs
[p, q] = rat(Fs / fs);
m = resample(m_orig, p, q);
m = m(:);

N = length(m);
t_fm = (0:N-1).' / Fs;
f_axis = (-floor(N/2):ceil(N/2)-1).' * (Fs / N);

% generate nbfm and wbfm 
% beta = df /fm_max
beta_nb = 0.2;                  %  beta << 1 (NBFM)
beta_wb = 5.0;                  %  beta > 1  (WBFM)

df_nb = beta_nb * fm_max;       % 0.2 * 4 kHz = 800 Hz
df_wb = beta_wb * fm_max;       % 5.0 * 4 kHz = 20 kHz

Ac = 1;
int_m = cumtrapz(t_fm, m);      % integrate message signal
% cumtrapz -> cumulative summation (integration)

s_nbfm = Ac * cos(2*pi*Fc*t_fm + 2*pi*df_nb * int_m);
s_wbfm = Ac * cos(2*pi*Fc*t_fm + 2*pi*df_wb * int_m);

% plot nbfm and wbfm -> centered, normalised, frequency domain nbfm and
% wbfm
S_nb_mag = abs(fftshift(fft(s_nbfm))) / N;
S_wb_mag = abs(fftshift(fft(s_wbfm))) / N;

figure('Name', 'FM Spectra');
subplot(2,1,1);
plot(f_axis/1000, S_nb_mag); grid on;
xlim([60, 140]); % Zoom around Fc = 100 kHz
xlabel('Frequency (kHz)'); ylabel('|S_{NBFM}(f)| / N');
title(sprintf('NBFM Spectrum (Fc = 100 kHz, \\beta = %.1f, BW \\approx %.1f kHz)', beta_nb, 2*fm_max/1000));

subplot(2,1,2);
plot(f_axis/1000, S_wb_mag); grid on;
xlim([60, 140]); % Zoom around Fc = 100 kHz
xlabel('Frequency (kHz)'); ylabel('|S_{WBFM}(f)| / N');
title(sprintf('WBFM Spectrum (Fc = 100 kHz, \\beta = %.1f, Carson BW \\approx %.1f kHz)', beta_wb, 2*(df_wb+fm_max)/1000));

% demodulation: diff + env detector (no noise)
demod_nb = fm_demod_diff_env(s_nbfm, Fs, fc);
demod_wb = fm_demod_diff_env(s_wbfm, Fs, fc);

% downsample back to original audio sample rate (fs) for plotting & playback
rec_nb = resample(demod_nb, q, p);
rec_wb = resample(demod_wb, q, p);

% match lengths with m_orig
L = min([length(m_orig), length(rec_nb), length(rec_wb)]);
m_ref  = m_orig(1:L);
rec_nb = rec_nb(1:L) / max(abs(rec_nb(1:L)));
rec_wb = rec_wb(1:L) / max(abs(rec_wb(1:L)));
t_play = (0:L-1).' / fs;

% plot demodulated time domain results
figure('Name', 'Demodulated Audio Comparison');
subplot(3,1,1);
plot(t_play, m_ref); grid on;
title('Original Filtered Message m(t)'); ylabel('Amplitude');

subplot(3,1,2);
plot(t_play, rec_nb); grid on;
title('Demodulated NBFM Output'); ylabel('Amplitude');

subplot(3,1,3);
plot(t_play, rec_wb); grid on;
title('Demodulated WBFM Output'); xlabel('Time (s)'); ylabel('Amplitude');

% 7. Play Demodulated Results
disp('Playing Demodulated NBFM...');
sound(rec_nb, fs);
pause(L/fs + 0.5);

disp('Playing Demodulated WBFM...');
sound(rec_wb, fs);


function m_rec = fm_demod_diff_env(s_fm, Fs, bw_lpf)
    % fm -> fm and am 
    ds = [0; diff(s_fm)] * Fs;
    
    % envelope detector with hilbert transform
    env = abs(hilbert(ds));
    
    % remove DC offset (2*pi*Fc*Ac)
    env_ac = env - mean(env);
    
    % ideal LPF with message bandwidth 4 kHz to remove high-freq ripples
    N = length(env_ac);
    f = (-floor(N/2):ceil(N/2)-1).' * (Fs / N);
    H = double(abs(f) <= bw_lpf);
    m_rec = real(ifft(ifftshift(fftshift(fft(env_ac)) .* H)));
end