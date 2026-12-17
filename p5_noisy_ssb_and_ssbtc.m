clc; clear; close all;
 
%% 1) load the filtered message and upsample it
load('variables.mat', 'x_filt', 'fs');   % x_filt = message after the 4 kHz LPF, fs = 48 kHz
m = x_filt(:);                           % make sure it's a column
 
Fc = 100e3;                              % carrier freq
Fs = 5*Fc;                               % new sampling freq = 500 kHz
m  = resample(m, Fs, fs);                % 48k -> 500k so the carrier fits
 
N  = length(m);
t  = (0:N-1).'/Fs;                       % time axis at the new rate
f  = (-floor(N/2):ceil(N/2)-1).' * (Fs/N);   % freq axis centered at 0 (has to use the NEW N)
 
%% 2) DSB-SC then ideal filter to keep only the LSB
dsb = m .* cos(2*pi*Fc*t);
 
% LSB = 96k to 100k, and the mirror at negative freqs so the output stays real
H_lsb = double(abs(f) >= Fc-4000 & abs(f) <= Fc);
ssb   = real(ifft(ifftshift(fftshift(fft(dsb)) .* H_lsb)));
 
% spectrum check, should only see the lower sideband
figure;
plot(f/1000, abs(fftshift(fft(ssb)))/N);
grid on; xlim([-110 110]);
xlabel('Frequency (kHz)'); ylabel('|S(f)|/N');
title('SSB-SC spectrum (LSB only, ideal filter)');
saveas(gcf, 'ssb_sc_spectrum.png');
 
%% 3) add noise, demodulate coherently (SNR = 0, 10, 30 dB)
snr_list = [0 10 30];
 
for k = 1:3
    sig_power = mean(abs(ssb).^2);                  % Measure signal power
    noise_power = sig_power / (10^(snr_list(k)/10)); % Compute target noise power
    noise = sqrt(noise_power) * randn(size(ssb));    % Generate white Gaussian noise
    r = ssb + noise;                                 % Add noise to signal
 
    v = r .* cos(2*pi*Fc*t);                  % multiply by local carrier (no phase/freq error)
    V = fftshift(fft(v));
    v_lp = real(ifft(ifftshift(V .* double(abs(f) <= 4000))));   % ideal LPF at 4 kHz kills the 2Fc term
    y = 4 * v_lp;                             % x4 to get the amplitude back (1/2 from DSB, 1/2 from SSB filter)
 
    y_audio = resample(y, fs, Fs);            % back to 48 kHz before playing
 
    % time + freq plots of the received message
    Na  = length(y_audio);
    t_k = (0:Na-1).'/fs;
    fa  = (-floor(Na/2):ceil(Na/2)-1).' * (fs/Na);
 
    figure;
    subplot(2,1,1);
    plot(t_k, y_audio); grid on;
    xlabel('Time (s)'); ylabel('Amplitude');
    title(sprintf('Demodulated SSB-SC, SNR = %d dB (time)', snr_list(k)));
 
    subplot(2,1,2);
    plot(fa/1000, abs(fftshift(fft(y_audio)))/Na); grid on;
    xlim([-8 8]);
    xlabel('Frequency (kHz)'); ylabel('|Y(f)|/N');
    title(sprintf('Demodulated SSB-SC, SNR = %d dB (spectrum)', snr_list(k)));
    saveas(gcf, sprintf('ssb_sc_snr%d.png', snr_list(k)));
 
    % play only the first 8 sec, full file takes too long to sit through
    drawnow;
    seg = y_audio(1:min(end, 8*fs));
    sound(seg / max(abs(seg)), fs);
    pause(9);                                 % wait so the clips don't overlap
 
    % keep the full audio for the report
    audiowrite(sprintf('ssb_snr%d.wav', snr_list(k)), y_audio/max(abs(y_audio)), fs);
end
 
%% 4) SSB-TC with envelope detection (no noise)
A  = 2*max(m);                       % DC bias = 2 x max of message
tc = (A + m) .* cos(2*pi*Fc*t);      % DSB-TC first
 
% same LSB filter but a bit of margin above Fc, otherwise the carrier
% sits right on the edge and can get cut
H_tc   = double(abs(f) >= Fc-4000 & abs(f) <= Fc+50);
TC     = fftshift(fft(tc));
ssb_tc = real(ifft(ifftshift(TC .* H_tc)));
 
env = abs(hilbert(ssb_tc));          % envelope detector
env = env - mean(env);               % remove the DC from the carrier
env_audio = resample(env, fs, Fs);   % back to 48 kHz
 
% the filter/hilbert mess up the very ends of the signal (big spike), so cut 50 ms off each side
trim = round(0.05*fs);
env_audio = env_audio(trim:end-trim);
 
% plots
figure;
subplot(3,1,1);
plot(t, ssb_tc); grid on;
xlabel('Time (s)'); ylabel('Amplitude');
title('SSB-TC waveform');
 
subplot(3,1,2);
plot(f/1000, abs(fftshift(fft(ssb_tc)))/N); grid on;
xlim([94 102]); ylim([0 0.02]);      % carrier is huge, sidebands are tiny at this scale
xlabel('Frequency (kHz)'); ylabel('|S(f)|/N');
title('SSB-TC spectrum');
 
t_a = (0:length(env_audio)-1).'/fs;
subplot(3,1,3);
plot(t_a, env_audio); grid on;
xlabel('Time (s)'); ylabel('Amplitude');
title('Received message (envelope detector)');
saveas(gcf, 'ssb_tc.png');
 
% zoomed spectrum so the LSB is actually visible
figure;
plot(f/1000, abs(fftshift(fft(ssb_tc)))/N); grid on;
xlim([94 102]); ylim([0 0.002]);
xlabel('Frequency (kHz)'); ylabel('|S(f)|/N');
title('SSB-TC spectrum (zoomed on the LSB)');
saveas(gcf, 'ssb_tc_zoom.png');
 
% play the first 8 sec
drawnow;
seg = env_audio(1:min(end, 8*fs));
sound(seg / max(abs(seg)), fs);
audiowrite('ssb_tc_received.wav', env_audio/max(abs(env_audio)), fs);