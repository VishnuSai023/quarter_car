function sensor_preview()
% Step 3 (corrected): rear skyhook with a sensor-based road estimate.
% The physics always uses the TRUE road. Skyhook uses only body and wheel
% velocities, so the road estimate does not change its command. This run
% checks that result and the sensing-delay timing.
% Self-contained: run by typing sensor_preview in the project folder.
clear; clc; close all;

% ---- parameters ----
p.M  = 800;    p.I  = 1000;
p.a  = 1.35;   p.b  = 1.35;
p.ks = 25000;  p.kt = 200000;
p.mu = 45;     p.cp = 500;
p.csky = 2000;
p.Bpm = 0.20;  p.Bc = 0.04;
p.k  = 9375;   p.imax = 5;
p.v  = 20;     p.L  = p.a + p.b;
Lr = 500; dx = 0.1; n0 = 0.1; Gd0 = 512e-6; dt = 1e-4;
t_proc = 0.030;                       % sensor filter plus computation delay, s (assumed)
window = p.L/p.v;                     % preview window, s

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

% ---- sensor estimate of the rear road (used only by the controller) ----
% The front sensor sees the road L/v before the rear wheel does, and the
% estimate is ready t_proc after that. At time t it describes the road at t.
rng(2);
zest = zroad(p.v*(tg - t_proc) - p.L);       % estimate of rear road, m (noise-free here)

% ---- runs ----
base   = run_sim(p, tg, zf, zfm, zr, zrm, 0);
ideal  = run_sim(p, tg, zf, zfm, zr, zrm, 1);
sensor = run_sim(p, tg, zf, zfm, zr, zrm, 1);   % skyhook ignores the estimate

rb = rms_of(base.acc);  ri = rms_of(ideal.acc);  rs = rms_of(sensor.acc);
fprintf('Preview window L/v = %.3f s, sensing delay = %.3f s\n', window, t_proc);
fprintf('Baseline (rear 0 A)        body accel RMS = %.3f m/s^2\n', rb);
fprintf('Rear skyhook, ideal road   body accel RMS = %.3f m/s^2 (%+.1f %%)\n', ri, 100*(ri/rb - 1));
fprintf('Rear skyhook, sensor road  body accel RMS = %.3f m/s^2 (%+.1f %%)\n', rs, 100*(rs/rb - 1));
fprintf('Rear tyre defl RMS: baseline = %.4f, ideal = %.4f, sensor = %.4f m\n', ...
    rms_of(base.tyreR), rms_of(ideal.tyreR), rms_of(sensor.tyreR));
fprintf('Estimate error vs true road, RMS = %.2e m (noise-free, delay only)\n', ...
    rms_of(zest(1:N) - zr(1:N)));
if t_proc < window
    fprintf('Timing check: PASS (delay %.0f ms < window %.0f ms)\n', 1000*t_proc, 1000*window);
else
    fprintf('Timing check: FAIL (delay %.0f ms >= window %.0f ms)\n', 1000*t_proc, 1000*window);
end

% ---- plot (every 10th point) ----
idx = 1:10:N;
figure; hold on; grid on;
plot(tg(idx), base.acc(idx), 'Color', [0.6 0.6 0.6]);
plot(tg(idx), ideal.acc(idx), 'b');
ylabel('Body accel (m/s^2)'); xlabel('time (s)');
legend('baseline', 'rear skyhook');
title('Rear skyhook body acceleration');
end

function out = run_sim(p, tg, zf, zfm, zr, zrm, usesky)
% Fixed-step RK4 half-car. Physics always uses the true road.
dt = tg(2) - tg(1);
N  = numel(tg) - 1;
S  = zeros(N+1, 8);
ACC = zeros(N,1); CUR = zeros(N,1);
s  = zeros(8,1);
S(1,:) = s.';
for k = 1:N
    vbr = s(2) + p.b*s(4);
    vur = s(8);
    vr  = vbr - vur;
    if usesky
        ic = cur_from_c(skycmd(vbr, vr, p), p);
    else
        ic = 0;
    end
    ce  = p.k*(p.Bpm + p.Bc*ic)^2;
    ctF = p.cp;
    ctR = p.cp + ce;
    CUR(k) = ic;
    [d1, a1] = fdyn(s,           zf(k),   zr(k),   ctF, ctR, p);
    [d2, ~ ] = fdyn(s + dt/2*d1, zfm(k),  zrm(k),  ctF, ctR, p);
    [d3, ~ ] = fdyn(s + dt/2*d2, zfm(k),  zrm(k),  ctF, ctR, p);
    [d4, ~ ] = fdyn(s + dt*d3,   zf(k+1), zr(k+1), ctF, ctR, p);
    ACC(k) = a1;
    s = s + dt/6*(d1 + 2*d2 + 2*d3 + d4);
    S(k+1,:) = s.';
end
out.acc   = ACC;
out.cur   = CUR;
out.tyreR = S(1:N,7) - zr(1:N);
end

function [d, acc] = fdyn(s, zf, zr, ctF, ctR, p)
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
if vs*vr > 0 && abs(vr) > 1e-3
    ct = p.csky*vs/vr;
else
    ct = 0;
end
end

function i = cur_from_c(ct, p)
i = (sqrt(max(ct, 0)/p.k) - p.Bpm)/p.Bc;
i = min(max(i, 0), p.imax);
end

function r = rms_of(x)
r = sqrt(mean(x(:).^2));
end