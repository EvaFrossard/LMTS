clear; clc;

% PARAMETRES
dx_total = 1;    
n_steps  = 10;
pause_t  = 0.01;       % 10 ms

x_ramp = linspace(0, dx_total, n_steps);

% Connwxion
dllPath = 'C:\Users\eva\Downloads\PI-Software-Suite-C-990.CD1\Development\C++\API\PI_GCS2_DLL_x64.dll';
headerPath = 'C:\Users\eva\Downloads\PI-Software-Suite-C-990.CD1\Development\C++\API\PI_GCS2_DLL.h';

loadlibrary(dllPath, headerPath);

Controller = PI_GCS_Controller();
C867 = Controller.ConnectUSB('124075944');
C867.CST(1, 'name');

C867.init();
C867.MOV('1', 'd');
position = C867.qPOS('1');
