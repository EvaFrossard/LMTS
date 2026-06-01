clear; clc; close all;

%% PARAMETERS
params.f_start  = 10; % Hz
params.f_end = 1000; % Hz
params.amp = 0.05; % Volts
params.duration = 15;% seconds
params.rate = 10000; % Hz sampling rate
nRuns = 10;
cylinder_d = 15;
mass = 120;


% SETUP SAVE FOLDER
resultsFolder = fullfile("C:\Users\eva\Documents\Master\MA4\Vibro\cylinder_measurements\15mm\base");
if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end

%% RUN MEASUREMENT
d = setupDAQ(params);

for i = 1:nRuns
    fprintf('Mesure %d / %d ...\n', i, nRuns);

    timestamp = string(datetime("now", "Format", "yyyy-MM-dd_HHmmss"));
    baseName  = fullfile(resultsFolder, mass + "g_run" + i + "_" + timestamp);

    [f, H_laser, coh_laser, outputSignal, inputSignalLaser] = runChirpSweep(d, params);

    plotResults(f, H_laser, outputSignal, inputSignalLaser, params);
    saveMeasurement(baseName, f, H_laser, coh_laser, outputSignal, inputSignalLaser, params);
end

%% ========================================================================
%% HELPER FUNCTIONS
%% ========================================================================

function d = setupDAQ(params)
    d = daq("ni");
    addoutput(d, "Dev1", "ao0", "Voltage");
    ch = addinput(d, "Dev1", "ai0", "Voltage");   % laser
    ch.TerminalConfig = "Differential";
    d.Rate = params.rate;
end

function [f, H_laser, coh_laser, outputSignal, inputSignalLaser] = runChirpSweep(d, params)

    N = params.duration * d.Rate;
    t = (0:N-1)' / d.Rate;

    % Logarithmic chirp excitation
    outputSignal = params.amp * chirp(t, params.f_start, params.duration, params.f_end, "logarithmic");

    % acquisition
    data = readwrite(d, outputSignal);
    inputSignalLaser = data.Dev1_ai0;

    % DC offset
    outputSignal     = outputSignal     - mean(outputSignal);
    inputSignalLaser = inputSignalLaser - mean(inputSignalLaser);

    % FRF estimation parameters
    nfft     = 4096;
    window   = hann(nfft);
    noverlap = nfft / 2;

    % FRF 1 : Laser / Output
    [H_laser, f] = tfestimate(outputSignal, inputSignalLaser, window, noverlap, nfft, d.Rate);
    coh_laser    = mscohere(outputSignal, inputSignalLaser, window, noverlap, nfft, d.Rate);
end

function plotResults(f, H_laser, outputSignal, inputSignalLaser, params)
    t = (0:length(outputSignal)-1) / params.rate;

    % RAW SIGNALS
    figure('Name', 'Raw Signals', 'NumberTitle', 'off');
    subplot(2,1,1);
    plot(t, outputSignal);
    xlabel('Time (s)'); ylabel('Voltage (V)');
    title('Excitation Chirp Output'); grid on;

    subplot(2,1,2);
    plot(t, inputSignalLaser);
    xlabel('Time (s)'); ylabel('Laser Signal (V)');
    title('Laser Camera Measurement'); grid on;

    sgtitle('Raw Acquired Signals');

    % FRF
    figure('Name', 'FRF – Laser', 'NumberTitle', 'off');
    semilogy(f, abs(H_laser));
    xlim([params.f_start, params.f_end]);
    xlabel('Frequency (Hz)'); ylabel('|H|');
    title('FRF Laser / Output'); grid on;
end

% -------------------------------------------------------------------------
function saveMeasurement(baseName, f, H_laser, coh_laser, ...
        outputSignal, inputSignalLaser, params)

    % --- .mat ---
    matFile = baseName + ".mat";
    save(matFile, ...
        'f', 'H_laser', 'coh_laser', ...
        'outputSignal', 'inputSignalLaser', ...
        'params', '-v7.3');

    % --- CSV ---
    csvFile = baseName + "_FRF.csv";
    T = table( ...
        f(:), ...
        real(H_laser(:)), imag(H_laser(:)), abs(H_laser(:)), angle(H_laser(:)), coh_laser(:), ...
        'VariableNames', { ...
            'frequency_Hz', ...
            'H_laser_real', 'H_laser_imag', 'H_laser_abs', 'H_laser_angle_rad', 'coh_laser_output' ...
        });
    writetable(T, csvFile);

    fprintf('Sauvegarde terminée :\n  %s\n  %s\n', matFile, csvFile);
end