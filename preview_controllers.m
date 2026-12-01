function preview_controllers()
% Step 5 (corrected): rear damper controllers with front-sensor preview.
%   base  : rear coil held at 0 A (passive baseline)
%   sky   : rear skyhook, no preview
%   skyff : rear skyhook using predicted relative velocity (preview feedforward)
%   gh    : rear groundhook, no preview
%   ghpv  : rear groundhook using predicted wheel velocity (preview groundhook)
% Preview: the front sensor measures the road at distance d at time d/v, and the
% estimate is ready tp later. The rear controller at time t uses the road it will
% meet at t + tl, where tl = L/v - tp (largest lead the sensor can deliver).
% Physics always uses the true road. Coil lag tau applies to all controlled cases.
% Self-contained: run by typing preview_controllers in the project folder.
clear; clc; close all;

% ---- parameters ----
p.M  = 800;    p.I  = 1000;
p.a  = 1.35;   p.b  = 1.35;
p.ks = 25000;  p.kt = 200000;
p.mu = 45;     p.cp = 500;
p.csky = 2000; p.cg = 2000;
p.Bpm = 0.20;  p.Bc = 0.04;
p.k  = 9375;   p.imax = 5;
p.v  = 20;     p.L  = p.a + p.b;
Lr = 500; dx = 0.1; n0 = 0.1; Gd0 = 512e-6; dt = 1e-4;
tau = 5e-3;                            % coil lag, s
tp  = 0.030;                           % sensing and processing delay, s
tl  = p.L/p.v - tp;                    % preview lead, s (0.105 s)

% ---- road: ISO 8608 class C, as a function of distance ----
rng(1);
x   = 0:dx:Lr-dx;
dn  = 1/Lr;
n   = dn:dn:1/(2*dx);
A   = sqrt(2*Gd0*(n/n0).^(-2)*dn);
phi = 2*pi*rand(size(n));
zx  = zeros(size(x));
for k = 1:numel(n)
    zx = zx + A(k)*cos(2*pi*n(k)*x + phi(k));
end
zroad = @(d) interp1(x, zx, d, 'linear', 0);

% ---- time grid and TRUE road under each tyre ----
tg  = (0:round(Lr/p.v/dt))'*dt;
N   = numel(tg) - 1;
zf  = zroad(p.v*tg);
zfm = zroad(p.v*(tg(1:end-1) + dt/2));
zr  = zroad(p.v*tg - p.L);
zrm = zroad(p.v*(tg(1:end-1) + dt/2) - p.L);

% ---- runs ----
modes  = {'base', 'sky', 'skyff', 'gh', 'ghpv'};
labels = {'Baseline (rear 0 A)        ', ...
          'Rear skyhook               ', ...
          'Rear skyhook + preview ff  ', ...
          'Rear groundhook            ', ...
          'Rear groundhook + preview  '};
R = cell(1, numel(modes));
for m = 1:numel(modes)
    R{m} = run_sim(p, tg, zf, zfm, zr, zrm, zroad, modes{m}, tau, tp, tl);
end

rb = rms_of(R{1}.acc);
fprintf('Coil lag %.0f ms, sensing delay %.0f ms, preview lead %.0f ms\n', ...
    1000*tau, 1000*tp, 1000*tl);
for m = 1:numel(modes)
    r = rms_of(R{m}.acc);
    fprintf('%s body accel = %.3f m/s^2 (%+.1f %%), rear tyre defl = %.4f m, travel = %.4f m\n', ...
        labels{m}, r, 100*(r/rb - 1), rms_of(R{m}.tyreR), rms_of(R{m}.travR));
end

% ---- plots (every 10th point) ----
idx = 1:10:N;
figure;
subplot(2,1,1); hold on; grid on;
plot(tg(idx), R{1}.acc(idx), 'Color', [0.6 0.6 0.6]);
plot(tg(idx), R{2}.acc(idx), 'b');
plot(tg(idx), R{3}.acc(idx), 'c');
ylabel('Body accel (m/s^2)'); legend('baseline', 'skyhook', 'skyhook + preview');
title('Rear damper: body acceleration');
subplot(2,1,2); hold on; grid on;
plot(tg(idx), R{1}.tyreR(idx), 'Color', [0.6 0.6 0.6]);
plot(tg(idx), R{4}.tyreR(idx), 'r');
plot(tg(idx), R{5}.tyreR(idx), 'm');
ylabel('Rear tyre deflection (m)'); xlabel('time (s)');
legend('baseline', 'groundhook', 'groundhook + preview');
title('Rear damper: tyre deflection');
end

function out = run_sim(p, tg, zf, zfm, zr, zrm, zroad, mode, tau, tp, tl)
% Fixed-step RK4 half-car. Front damper is passive. Rear coil follows the
% controller command through a first-order lag tau.
dt = tg(2) - tg(1);
N  = numel(tg) - 1;
S  = zeros(N+1, 8);
ACC = zeros(N,1);
s  = zeros(8,1);
ie = 0;
S(1,:) = s.';
for k = 1:N
    t   = tg(k);
    vbr = s(2) + p.b*s(4);             % rear body attachment velocity
    vur = s(8);                        % rear wheel velocity
    vr  = vbr - vur;                   % rear relative velocity
    % road point the rear wheel will meet at t + tl, known from the front sensor
    xp  = p.v*(t + tl) - p.L;
    vroad = p.v*(zroad(xp + 0.1) - zroad(xp))/0.1;   % predicted road velocity, m/s
    switch mode
        case 'base'
            ic = 0;
        case 'sky'
            ic = cur_from_c(skycmd(vbr, vr, p), p);
        case 'skyff'
            ic = cur_from_c(skycmd(vbr, vbr - vroad, p), p);   % predicted relative velocity
        case 'gh'
            ic = cur_from_c(ghcmd(vur, vr, p), p);
        case 'ghpv'
            ic = cur_from_c(ghcmd(vroad, vr, p), p);           % predicted wheel velocity
    end
    if tau > 0
        ie = ic + (ie - ic)*exp(-dt/tau);                      % exact coil lag
    else
        ie = ic;
    end
    ce  = p.k*(p.Bpm + p.Bc*ie)^2;
    ctF = p.cp;
    ctR = p.cp + ce;
    [d1, a1] = fdyn(s,           zf(k),   zr(k),   ctF, ctR, p);
    [d2, ~ ] = fdyn(s + dt/2*d1, zfm(k),  zrm(k),  ctF, ctR, p);
    [d3, ~ ] = fdyn(s + dt/2*d2, zfm(k),  zrm(k),  ctF, ctR, p);
    [d4, ~ ] = fdyn(s + dt*d3,   zf(k+1), zr(k+1), ctF, ctR, p);
    ACC(k) = a1;
    s = s + dt/6*(d1 + 2*d2 + 2*d3 + d4);
    S(k+1,:) = s.';
end
out.acc   = ACC;
out.tyreR = S(1:N,7) - zr(1:N);
out.travR = S(1:N,1) + p.b*S(1:N,3) - S(1:N,7);
end

function [d, acc] = fdyn(s, zf, zr, ctF, ctR, p)
% Half-car equations of motion.
zb = s(1); vb = s(2); th = s(3); w = s(4);
zuf = s(5); vuf = s(6); zur = s(7); vur = s(8);
zbf = zb - p.a*th;  vbf = vb - p.a*w;
zbr = zb + p.b*th;  vbr = vb + p.b*w;
Sf = p.ks*(zbf - zuf) + ctF*(vbf - vuf);
Sr = p.ks*(zbr - zur) + ctR*(vbr - vur);
Ff = -Sf;  Fr = -Sr;
acc = (Ff + Fr)/p.M;
d = [ vb;
      acc;
      w;
      (-p.a*Ff + p.b*Fr)/p.I;
      vuf;
      (Sf - p.kt*(zuf - zf))/p.mu;
      vur;
      (Sr - p.kt*(zur - zr))/p.mu ];
end

function ct = skycmd(vs, vr, p)
% Skyhook damping target, N*s/m.
if vs*vr > 0 && abs(vr) > 1e-3
    ct = p.csky*vs/vr;
else
    ct = 0;
end
end

function ct = ghcmd(vu, vr, p)
% Groundhook damping target, N*s/m.
if vu*vr < 0 && abs(vr) > 1e-3
    ct = -p.cg*vu/vr;
else
    ct = 0;
end
end

function i = cur_from_c(ct, p)
% Coil current for a damping target, clipped to 0 to imax.
i = (sqrt(max(ct, 0)/p.k) - p.Bpm)/p.Bc;
i = min(max(i, 0), p.imax);
end

function r = rms_of(x)
r = sqrt(mean(x(:).^2));
end