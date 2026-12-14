%% Graphing and Saving Processedm Audio

file = 'eric.wav';
fc = 4000; % LPF cutoff freq

[x_original,fs] = audioread(file);

% converting to mono
if(size(x_original,2) > 1)
    x_original = mean(x_original,2);
end
x_original = x_original(:);

fprintf('Loaded "%s" | Fs = %.0f Hz | Samples = %d | Duration = %.2f s\n', file,fs,length(x_original),length(x_original)/fs);

[x_filt,fs,t,f,X_mag,X_filt_mag] = prepare_audio(file,fc,true);
pause(length(x_filt)/fs+1);
% Reconstruction Difference
diff_sig = x_original - x_filt;
rms_error = rms(diff_sig);
snr_filt_dB = 10*log10(sum(x_original.^2) / sum(diff_sig.^2));
fprintf('RMS difference after passing 4 kHz LPF: %.5f | Retained energy ratio: %.2f dB\n',rms_error,snr_filt_dB);

% Plot.1 OG VS Filtered in Time-Domain
figure
subplot(2,1,1)
plot(t,x_original)
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Original Audio Signal (Time Domain)');

subplot(2,1,2)
plot(t,x_filt)
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Filtered Audio Signal (BW = 4 kHz, Time Domain)');

% Plot.2 OG VS Filtered in Freq-Spectrum
figure
subplot(2,1,1)
plot(f/1000,X_mag)
grid on;
xlim([-fs/2000,fs/2000]);
xlabel('Frequency (kHz)');
ylabel('|X(f)| / N');
title(sprintf('Original Audio Spectrum (Fs = %.1f kHz)',fs/1000));

subplot(2,1,2)
plot(f/1000,X_filt_mag)
grid on;
xlim([-10,10]);
xlabel('Frequency (kHz)');
ylabel('|X_{filtered}(f)| / N');
title('Filtered Audio Spectrum (Ideal LPF at 4 kHz)');

% Saveing Variables (pls call this using [load('variables.mat');])
% 3shan kolena nesta5dem same variables
save('variables.mat','x_original','x_filt','fs','t','f','X_mag','X_filt_mag','fc');


%%
load('variables.mat');
Fs_og=fs;
m_filtered=x_filt(:);

%resample filtered audio
Fc=100e3;
Fs_mod=5*Fc;
%resample rat=500000/48000=125/12
[P,Q]=rat(Fs_mod/Fs_og);
m_up=resample(m_filtered,P,Q);

%time vec for upsampled sig
N_mod=length(m_up);
t_mod=(0:N_mod-1).'/Fs_mod;
%% Gen dsb-sc and dsb-tc
carrier=cos(2*pi*Fc*t_mod);
%DSB-SC: s_SC(t)=m(t)*cos(2*pi*Fc*t)
s_DSB_SC=m_up.*carrier;
%DSB-TC: DC bias=2*max(|m(t)|), giving mod index mu=0.5
DC_bias=2*max(abs(m_up));
s_DSB_TC=(DC_bias+m_up).*carrier;

%% plot frq spectra of dsb
f_mod_khz=(-floor(N_mod/2):ceil(N_mod/2)-1).'*(Fs_mod/N_mod)/1e3;
S_SC_mag=abs(fftshift(fft(s_DSB_SC)))/N_mod;
S_TC_mag=abs(fftshift(fft(s_DSB_TC)))/N_mod;

figure('Name','Exp 1 - DSB Modulated Spectra','Color','w');
subplot(2,1,1);
plot(f_mod_khz,S_SC_mag,'b','LineWidth',1);
title('DSB-SC Modulated Signal Spectrum (Fc=100kHz, Fs=500kHz)');
xlabel('Frequency (kHz)');
ylabel('|S_{DSB-SC}(f)|/N'); xlim([-150 150]);
grid on;

subplot(2,1,2);
plot(f_mod_khz,S_TC_mag,'r','LineWidth',1);
title('DSB-TC Modulated Signal Spectrum (DC Bias=2 \times max|m(t)|, \mu=0.5)');
xlabel('Frequency (kHz)');
ylabel('|S_{DSB-TC}(f)|/N'); xlim([-150 150]);
grid on;

saveas(gcf,'DSB_Spectra.png');

%% env detection
env_SC=abs(hilbert(s_DSB_SC));
env_TC=abs(hilbert(s_DSB_TC));

%remove dc offset from dsb-tc env
rec_TC=env_TC-mean(env_TC);
rec_SC=env_SC-mean(env_SC);

%% plot time domain waveforms
figure('Name','Exp 1 - Envelope Detection Waveforms','Color','w');
subplot(3,1,1);
plot(t_mod,m_up,'k','LineWidth',1);
title('Original Filtered Message Signal m(t)');
xlabel('Time (s)');
ylabel('Amplitude'); xlim([0 max(t_mod)]);
grid on;

subplot(3,1,2);
plot(t_mod,env_SC,'b','LineWidth',1);
title('Demodulated DSB-SC using Envelope Detector (Distorted)');
xlabel('Time (s)');
ylabel('Amplitude'); xlim([0 max(t_mod)]);
grid on;

subplot(3,1,3);
plot(t_mod,rec_TC,'r','LineWidth',1);
title('Demodulated DSB-TC using Envelope Detector (Accurate Recov)');
xlabel('Time (s)');
ylabel('Amplitude'); xlim([0 max(t_mod)]);
grid on;

saveas(gcf,'Env_Waveforms.png');

%% downsample and play
audio_rec_TC=resample(rec_TC,Q,P);
audio_rec_SC=resample(rec_SC,Q,P);

%normalize
audio_rec_TC=audio_rec_TC/max(abs(audio_rec_TC));
audio_rec_SC=audio_rec_SC/max(abs(audio_rec_SC));

disp('Playing DSB-TC Envelope Detected Audio ...');
sound(audio_rec_TC,Fs_og);
pause(length(audio_rec_TC)/Fs_og+1);

disp('Playing DSB-SC Envelope Detected Audio ...');
sound(audio_rec_SC,Fs_og);

save('mem2_vars.mat','s_DSB_SC','m_up','t_mod','Fc','Fs_mod','Fs_og','P','Q');

%% function for preparing audio in time and freq domaibn after and before passing ideal LPF
function [x_filt,fs,t,f,X_mag,X_filt_mag] = prepare_audio(file,fc,play)
    if(nargin < 2 || isempty(fc)) % nargin returns how many i/p arguments were passed to function
        fc = 4000; % 4 kHz default BW
    end
    if(nargin < 3 || isempty(file))
        play = false;
    end
 
    [x,fs] = audioread(file);

    % converting to mono
    if(size(x,2) > 1)
        x = mean(x,2);
    end
    x = x(:);

    N = length(x);
    t = (0:N-1).'/fs; % .' is non-conjugate transpose (this line creates time vector for each audio sample)

    f = (-floor(N/2):ceil(N/2)-1).'*(fs/N); % freq axis centred at 0 Hz
    
    % spectrum of original audio
    X_shift = fftshift(fft(x)); 
    X_mag = abs(X_shift) / N;

    % LPF
    H= double(abs(f) <= fc);
    X_filt_shift = X_shift.*H;
    X_filt_mag = abs(X_filt_shift) / N;
    x_filt = real(ifft(ifftshift(X_filt_shift))); % return to time domain
    
    % play audio if needed
    if(play)
        peak = max(abs(x_filt));
        if(peak > 1)
            sound(x_filt / peak, fs);
        else
            sound(x_filt,fs);
        end
    end
end

