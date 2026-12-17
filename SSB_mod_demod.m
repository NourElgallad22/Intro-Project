clear; clc; close all;
%reusing variables.mat
load('variables.mat'); 
fs_og = fs; %og audio sample rate
m_filtered = x_filt(:);% ensures the 4khz lpf-ed message its a column vector

Fc = 100000;
Fs_mod = 5*Fc; % = 500k
[P,Q] = rat(Fs_mod / fs_og);
m_up = resample(m_filtered,P,Q); %upsampling from fs_og to fs_mod

N_mod = length(m_up);
time_mod = (0:N_mod-1).' / Fs_mod;
f_mod= (-floor(N_mod/2):ceil(N_mod/2)-1).' *(Fs_mod / N_mod);%freq axis
f_mod_khz = f_mod / 1000;

carrier = cos(Fc*2*pi*time_mod);
%forming DSB_SC first
DSB = m_up .* carrier;
DSB_freq = fft(DSB);
DSB_shift = fftshift(DSB_freq); %centers 0 freq
DSB_mgntd = abs(DSB_shift) / N_mod;%magnitude
figure('Name','DSB-SC modulated signal spectrum');
plot(f_mod_khz, DSB_mgntd);
title('DSB-SC modulation signal spectrum (Fc= 100KHz, Fs= 500kHz)');
xlim([-150 150]);%since fc @ 100k
grid on;

%% ideal filter to keep only LSB
filt_ideal_LSB = double(((f_mod >= (Fc - fc)) & (f_mod <= Fc)) | ((f_mod >= -Fc) & (f_mod <= -(Fc - fc))));
%first sec picks up freq in the + LSB range (96k --> 100k) leaving USB behind
%second sec does the same for the - LSB range

LSB_shift = DSB_shift .* filt_ideal_LSB; %ideal LSB filter to shifted DSB-SC spectrum
time_ideal_LSB = real(ifft(ifftshift(LSB_shift)));
mag_ideal_LSB = abs(LSB_shift)/ N_mod ; %normalized magnitude spectrum

figure('Name','Ideal LSB Spectrum');
plot(f_mod_khz, mag_ideal_LSB);
title('SSB_SC LSB Spectrum using ideal filter');
xlabel('Frequency (kHz)');
ylabel('normalized magnitude (f) / N'); %CHECKKKKKKKKKKKKk
xlim([-150 150]);
grid on;

%% coherent demodulation w.o noise
mix_ideal = time_ideal_LSB .* (2*carrier);
mix_ideal_shift = fftshift(fft(mix_ideal)); %centered freq spect of mixed signal

H_ideal_LPF = double(abs(f_mod) <= fc); % Creates ideal low-pass filter mask passing up to fc (4 kHz)
demod_ideal_shift = mix_ideal_shift .* H_ideal_LPF;

demod_ideal_mod = real(ifft(ifftshift(demod_ideal_shift)));%demod spectrum back to time domain
demod_ideal_mag = abs(demod_ideal_shift) / N_mod;

audio_rec_ideal = resample(demod_ideal_mod, Q, P);
audio_rec_ideal = audio_rec_ideal / max(abs(audio_rec_ideal));%norm. to 1 to prevent clipping

figure('Name' ,'Ideal SSB Demodulated Signal (time and freq)');
subplot(2,1,1);
plot(time_mod, demod_ideal_mod);
title('Recovered Signal(LSB + Coherent Demod)in Time Domain');
xlabel('Time(s)');
ylabel('Amplitude');

grid on;

subplot(2,1,2);
plot(f_mod_khz,demod_ideal_mag);
title('Recovered Signal Spectrum(LSB + coherent demod) in freq');
xlabel('Frequency(kHz)');
ylabel('normalized magnitude');
xlim([-15 15]); %4k
grid on;

disp('Playing demodulated audio (Ideal LSB, No Noise)...'); % playback status message
sound(audio_rec_ideal, fs_og);  % Plays recovered audio at fs_og
pause(length(audio_rec_ideal) / fs_og + 1);%stop execution until playback finishes plus 1 second

%% repeat with practical 4th order butterworth
[b_bp,a_bp]= butter(2, [(Fc - fc) Fc ] / (Fs_mod / 2), 'bandpass');
LSB_butter = filter(b_bp,a_bp,DSB);

LSB_butter_mag = abs(fftshift(fft(LSB_butter)))/N_mod;

figure('Name', 'Butterworth LSB Spectrum');
plot(f_mod_khz,LSB_butter_mag);
title('SSB-SC LSB spectrum using 4th order Butterworth Filter');
xlabel('Frequency (kHz)');
ylabel(' LSB-butter');
xlim([-150 150]);
grid on;
 % coherent demodulation+butter lpf
 mix_butter = LSB_butter .* (2*carrier);
 [b_lp,a_lp] = butter(4, fc / (Fs_mod/2), 'low');
 demod_butter = filter(b_lp,a_lp, mix_butter);
 demod_butter_mag = abs(fftshift(fft(demod_butter))) / N_mod;
 
 %downsampling--> og
audio_rec_butt = resample(demod_butter, Q, P);
audio_rec_butt = audio_rec_butt / max(abs(audio_rec_butt));

figure('Name', 'butterworth SSB Demodulated Signal (time and freq)');
subplot(2,1,1);
plot(time_mod, demod_butter);
title('Recovered Signal (4th-Order Butterworth LSB + Coherent Demod) - Time Domain');
xlabel('Time (s)');
ylabel('Amplitude');
xlim([-15 15]); %4k
grid on;


subplot(2,1,2);
plot(f_mod_khz, demod_butter_mag);
title('Recovered Signal Spectrum (4th-Order Butterworth LSB + Coherent Demod)');
xlabel('Frequency (kHz)');
ylabel('|M_{rec,butt}(f)| / N');
grid on;

disp('Playing demodulated audio (4th-Order Butterworth LSB, No Noise)...');
sound(audio_rec_butt, fs_og);
pause(length(audio_rec_butt) / fs_og + 1);
 
save('memb4_ssb_vars.mat' , 'DSB','time_ideal_LSB', 'LSB_butter', 'demod_ideal_mod', 'demod_butter', 'audio_rec_ideal', 'audio_rec_butt', 'time_mod','f_mod','Fc','fs_og','P','Q');