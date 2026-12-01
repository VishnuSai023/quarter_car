% actuator.m : eddy-current actuator check (coil current -> damping -> force)
% Run by typing: actuator
% Physics: c = k*B^2, with B = Bpm + Bc*i. Force F = c*vrel, always opposing motion.
% All constants are assumed; calibrate later.
clear; clc; close all;

i_list = 0:0.5:5;                         % coil current, A
c_list = eddy_actuator(i_list, 1);        % damping at each current
fprintf('c at i = 0 A: %.0f N*s/m\n', eddy_actuator(0, 1));
fprintf('c at i = 5 A: %.0f N*s/m\n', eddy_actuator(5, 1));

v = linspace(-0.5, 0.5, 201);             % relative velocity, m/s
[~, F0] = eddy_actuator(0, v);
[~, F5] = eddy_actuator(5, v);

figure;
subplot(1,2,1);
plot(i_list, c_list, 'o-'); grid on;
xlabel('Coil current i (A)'); ylabel('Damping c (N*s/m)');
title('Damping vs coil current');

subplot(1,2,2);
plot(v, F0, 'b', v, F5, 'r'); grid on;
xlabel('Relative velocity (m/s)'); ylabel('Force (N)');
legend('i = 0 A', 'i = 5 A', 'Location', 'best');
title('Force vs velocity');

% ---- local function: eddy-current actuator ----
function [c, F] = eddy_actuator(i, vrel)
i = min(max(i, 0), 5);       % coil current limited to 0 to 5 A
Bpm = 0.40;                  % magnet field at tube, T (assumed)
Bc  = 0.04;                  % coil field per amp, T/A (assumed)
k   = 9375;                  % calibration: gives c = 1500 N*s/m at i = 0
B = Bpm + Bc*i;
c = k*B.^2;                  % damping, N*s/m
F = c.*vrel;                 % force, N
end