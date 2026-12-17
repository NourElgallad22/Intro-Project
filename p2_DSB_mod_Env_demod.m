clc; clear; close all;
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
