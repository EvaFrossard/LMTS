clear; clc;

% Parameters
ao_voltage = 0.5;   % Volts
duration = 2;       % seconds
rate = 500;       % Hz

% DAQ setup
d = daq("ni");
addoutput(d,"Dev1","ao0","Voltage"); % only output, no input
d.Rate = rate;

t = (0:1/rate:duration)';
outputSignal = ao_voltage * ones(length(t),1); % const signal

write(d, outputSignal);   % write bc no input, otherwise readwrite

figure
plot(t, outputSignal)
xlabel('Time (s)')
ylabel('AO Voltage (V)')
title('Test actuator output')

clear d