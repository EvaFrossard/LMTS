clear; clc;
% % Create a folder to store results with timestamp
% resultsFolder = fullfile(pwd, "measurement_results");
% if ~exist(resultsFolder, 'dir')
%     mkdir(resultsFolder);
% end
% timestamp = datetime(now, "yyyy-mm-dd_HHMMSS");
% baseName = fullfile(resultsFolder, ["chirp_result_" timestamp]);
% 
% % Define file names for MATLAB .mat and CSV exports
% matFile = baseName + ".mat";
% csvFile_H = baseName + "_H.csv";
% csvFile_f = baseName + "_f.csv";
% 
% % Save filenames (useful when loading)
% meta.files = struct('mat', char(matFile), 'H_csv', char(csvFile_H), 'f_csv', char(csvFile_f));
% 
% % Provide variables to caller: results will be saved after measurement completes
% saveResultsInfo.resultsFolder = resultsFolder;
% saveResultsInfo.baseName = baseName;
% saveResultsInfo.matFile = matFile;
% saveResultsInfo.csvFile_H = csvFile_H;
% saveResultsInfo.csvFile_f = csvFile_f;
% 
% % Attach saveResultsInfo to base workspace so runChirpSweep / plotResults can use it
% assignin('base', 'saveResultsInfo', saveResultsInfo);
% 
% params = getParameters();
% d = setupDAQ(params);
% 
% [f, H] = runChirpSweep(d, params);
% 
% plotResults(f, H);
% saveMeasurement(f, H, outputSignal, inputSignal, params);
% 
% clear d
% 
% function params = getParameters()
%     params.f_start = 10;       % Hz
%     params.f_end   = 1000;     % Hz
%     params.amp     = 0.1;     % Volts (TODO: demander Thomas)
%     params.duration = 5;     % seconds 
%     params.rate = 10000;      % sampling rate 
% end
% 
% function d = setupDAQ(params)
%     d = daq("ni");
% 
%     addoutput(d,"Dev1","ao0","Voltage");
% 
%     ch = addinput(d,"Dev1","ai0","Voltage");
%     ch.TerminalConfig = "Differential"; % Measure voltage diff
% 
%     d.Rate = params.rate;
% end
% 
% function [f, H] = runChirpSweep(d, params)
% 
%     t = (0:1/d.Rate:params.duration)';
%     outputSignal = params.amp * chirp(t, params.f_start, params.duration, params.f_end,"linear"); % linear chirp
% 
%     % Run synchronized output + input
%     data = readwrite(d, outputSignal);
%     inputSignal = data.Dev1_ai0;
% 
%     % Optional: remove mean TODO: voir DC offset
%     % inputSignal  = inputSignal  - mean(inputSignal);
%     % outputSignal = outputSignal - mean(outputSignal);
% 
%     % Transfer function estimate
%     [H, f] = tfestimate(outputSignal, inputSignal, hanning(2048), 1024, 2048, d.Rate);
% end

function plotResults(f, H)

    plot(f, 20*log10(abs(H)))
    xlabel('Frequency (Hz)')
    ylabel('Magnitude (dB)')
    xlim([0,1000])
    grid on
end

% 
% function saveMeasurement(f, H, outputSignal, inputSignal, params)
%     info = evalin('base', 'saveResultsInfo');
% 
%     % Save MATLAB .mat (preserves complex H)
%     save(info.matFile, 'f', 'H', 'outputSignal', 'inputSignal', 'params', '-v7.3');
% 
%     % Save frequency vector and magnitude & phase of H
%     T = table(f(:), real(H(:)), imag(H(:)), abs(H(:)), angle(H(:)), ...
%         'VariableNames', {'frequency_Hz','H_real','H_imag','H_abs','H_angle_rad'});
%     writetable(T, info.csvFile_H);
% 
%     % Also save f alone for convenience
%     writetable(table(f(:), 'VariableNames', {'frequency_Hz'}), info.csvFile_f);
% end
% 
clear; clc; close all;


%%   PARAMETERS  
params.f_start  = 10;        % Hz
params.f_end    = 1000;      % Hz
params.amp      = 0.1;       % Volts
params.duration = 15;         % seconds
params.rate     = 10000;     % Hz sampling rate

%%   SETUP SAVE FOLDER  
resultsFolder = fullfile(pwd, "measurement_results");
if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end

timestamp = string(datetime("now","Format","yyyy-MM-dd_HHmmss"));
baseName  = fullfile(resultsFolder, "chirp_result_" + timestamp);

%%   RUN MEASUREMENT  
d = setupDAQ(params);

[f, H, coh, outputSignal, inputSignal] = runChirpSweep(d, params);

clear d

%%   ANALYSIS  
bw = computeBandwidth(f, H);

%%   PLOT RESULTS  
plotResults(f, H);
disp('PLOT')

%%   SAVE RESULTS  
saveMeasurement(baseName, f, H, coh, outputSignal, inputSignal, params, bw);

disp("Estimated -3 dB Bandwidth: " + bw + " Hz")

%% HELPER FUNCTIONS
function d = setupDAQ(params)

    d = daq("ni");

    addoutput(d,"Dev1","ao0","Voltage");
    ch = addinput(d,"Dev1","ai0","Voltage");
    ch.TerminalConfig = "Differential";

    d.Rate = params.rate;
end

function [f, H, coh, outputSignal, inputSignal] = runChirpSweep(d, params)

    N = params.duration * d.Rate;
    t = (0:N-1)'/d.Rate;

    % Linear chirp excitation
    outputSignal = params.amp * ...
        chirp(t, params.f_start, params.duration, params.f_end, "logarithmic");

    % Run synchronized acquisition
    data = readwrite(d, outputSignal);
    inputSignal = data.Dev1_ai0;

    % Remove DC offset
    outputSignal = outputSignal - mean(outputSignal);
    inputSignal  = inputSignal  - mean(inputSignal);

    % FRF estimation parameters
    nfft = 4096;
    window = hann(nfft);
    noverlap = nfft/2;

    % Transfer function estimate
    [H, f] = tfestimate(outputSignal, inputSignal, ...
                        window, noverlap, nfft, d.Rate);

    % Coherence (quality metric)
    coh = mscohere(outputSignal, inputSignal, ...
                   window, noverlap, nfft, d.Rate);
end

function bw = computeBandwidth(f, H)

    mag = 20*log10(abs(H));

    % Reference = low-frequency gain
    ref = mag(find(f > 0, 1));

    idx = find(mag <= ref - 3, 1);

    if isempty(idx)
        bw = NaN;
    else
        bw = f(idx);
    end
end

% function plotResults(f, H, coh, bw)
% 
%     figure;
% 
%     % ===== Magnitude =====
%     subplot(3,1,1)
%     semilogx(f, 20*log10(abs(H)), 'LineWidth', 1.5)
%     hold on
%     if ~isnan(bw)
%         xline(bw,'r--','LineWidth',1.2);
%     end
%     grid on
%     ylabel('Magnitude (dB)')
%     title('Frequency Response Function')
% 
%     % ===== Phase =====
%     subplot(3,1,2)
%     semilogx(f, unwrap(angle(H))*180/pi, 'LineWidth', 1.5)
%     grid on
%     ylabel('Phase (deg)')
% 
%     % ===== Coherence =====
%     subplot(3,1,3)
%     semilogx(f, coh, 'LineWidth', 1.5)
%     grid on
%     ylim([0 1])
%     ylabel('Coherence')
%     xlabel('Frequency (Hz)')
% end

function saveMeasurement(baseName, f, H, coh, outputSignal, inputSignal, params, bw)

    matFile = baseName + ".mat";
    csvFile = baseName + "_FRF.csv";

    save(matFile, 'f','H','coh','outputSignal','inputSignal','params','bw','-v7.3');

    T = table(f(:), ...
              real(H(:)), imag(H(:)), ...
              abs(H(:)), angle(H(:)), ...
              coh(:), ...
        'VariableNames', {'frequency_Hz','H_real','H_imag','H_abs','H_angle_rad','coherence'});

    writetable(T, csvFile);
end

