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

%% Graphing and Saving Processedm Audio
clc; clear; close all;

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
title('Original Audio Spectrum (Fs = %.1f kHz)',fs/1000);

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

