%% Loading Audio

load('variables.mat');

Fc = 100e3;
Fs = 500e3;
fc = 4000;

% Change sampling frequency
m = resample(x_filt, Fs, fs);

N = length(m);
t = (0:N-1)'/Fs;

% Frequency axis
f = (-floor(N/2):ceil(N/2)-1)'*(Fs/N);

%% DSB-SC Modulation

% Generate carrier and modulate the message
carrier = cos(2*pi*Fc*t);
s = m .* carrier;

%% Coherent Detection at Different SNR Values

SNR_values = [0 10 30];

% Ideal LPF
H = double(abs(f) <= fc);

for k = 1:length(SNR_values)

    SNR = SNR_values(k);

    % Calculate noise power
    signal_power = mean(s.^2);
    noise_power = signal_power / (10^(SNR/10));

    % Generate and add noise
    noise = sqrt(noise_power)*randn(size(s));
    r = s + noise;

    % Coherent demodulation
    local_carrier = 2*cos(2*pi*Fc*t);
    demod = r .* local_carrier;

    % Convert signals to frequency domain
    R_shift = fftshift(fft(r));
    D_shift = fftshift(fft(demod));

    % Apply ideal LPF
    D_filt_shift = D_shift .* H;
    x_rec = real(ifft(ifftshift(D_filt_shift)));

    %% Plot Results

    figure

    subplot(2,2,1)
    plot(t,r)
    xlim([0 0.001])
    grid on;
    xlabel('Time (s)');
    ylabel('Amplitude');
    title(['Received Signal - SNR = ',num2str(SNR),' dB']);

    subplot(2,2,2)
    plot(f/1000,abs(R_shift)/N)
    xlim([-120 120])
    grid on;
    xlabel('Frequency (kHz)');
    ylabel('Magnitude');
    title('Received Signal Spectrum');

    subplot(2,2,3)
    plot(t,x_rec)
    xlim([0 0.01])
    grid on;
    xlabel('Time (s)');
    ylabel('Amplitude');
    title('Recovered Signal');

    subplot(2,2,4)
    plot(f/1000,abs(D_filt_shift)/N)
    xlim([-10 10])
    grid on;
    xlabel('Frequency (kHz)');
    ylabel('Magnitude');
    title('Recovered Signal Spectrum');

    % Play recovered audio
    audio_rec = resample(x_rec,fs,Fs);
    soundsc(audio_rec,fs);

    pause(length(audio_rec)/fs + 1);

end

%% Carrier Frequency Error

Fc_tx = 100.1e3;
Fc_rx = 100e3;

% Calculate frequency error
frequency_error = Fc_tx - Fc_rx;
fprintf('Frequency Error = %.2f Hz\\n',frequency_error);

% Generate signal with frequency error
s_error = m .* cos(2*pi*Fc_tx*t);

% Demodulate using receiver carrier
demod_error = 2*s_error .* cos(2*pi*Fc_rx*t);

% Apply ideal LPF
D_error_shift = fftshift(fft(demod_error));
D_error_filt = D_error_shift .* H;

x_error = real(ifft(ifftshift(D_error_filt)));

% Plot results
figure

subplot(2,1,1)
plot(t,x_error)
xlim([0 0.05])
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Recovered Signal with Frequency Error');

subplot(2,1,2)
plot(f/1000,abs(fftshift(fft(x_error)))/N)
xlim([-5 5])
grid on;
xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('Frequency Error Spectrum');

% Play recovered audio
audio_error = resample(x_error,fs,Fs);
soundsc(audio_error,fs);

%% Phase Error = 20 Degrees

phase_error = 20*pi/180;

% Generate receiver carrier with phase error
s_phase = m .* cos(2*pi*Fc*t);
carrier_error = 2*cos(2*pi*Fc*t + phase_error);

% Demodulate the signal
demod_phase = s_phase .* carrier_error;

% Apply ideal LPF
D_phase_shift = fftshift(fft(demod_phase));
D_phase_filt = D_phase_shift .* H;

x_phase = real(ifft(ifftshift(D_phase_filt)));

% Calculate amplitude factor
amplitude_factor = cos(phase_error);
fprintf('Phase Error = 20 degrees, Amplitude Factor = %.4f\\n',amplitude_factor);

% Plot results
figure

subplot(2,1,1)
plot(t,x_phase)
xlim([0 0.01])
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Recovered Signal with Phase Error');

subplot(2,1,2)
plot(f/1000,abs(fftshift(fft(x_phase)))/N)
xlim([-10 10])
grid on;
xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('Phase Error Spectrum');

% Play recovered audio
audio_phase = resample(x_phase,fs,Fs);
soundsc(audio_phase,fs);
