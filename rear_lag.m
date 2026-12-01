function rear_lag()
% Step 4: rear skyhook with coil lag (0, 1, 5, 20 ms) on the half-car.
% The rear damper uses a sensor-based road estimate with a 30 ms delay, which
% skyhook does not use. Lag is applied to the rear coil current.
% Self-contained: run by typing rear_lag in the project folder.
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
taus = [0 1e-3 5e-3 20e-3];           % coil time constants, s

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

% ---- time grid and road under each tyre ----
tg  = (0:round(Lr/p.v/dt))'*dt;
N   = numel(tg) - 1;
zf  = zroad(p.v*tg);
zfm = zroad(p.v*(tg(1:end-1) + dt/2));
zr  = zroad(p.v*tg - p.L);
zrm = zroad(p.v*(tg(1:end-1) + dt/2) - p.L);

% ---- baseline and lag sweep ----
base = run_sim(p, tg, zf, zfm, zr, zrm, 0, 0);
rb = rms_of(base.acc);
fprintf('Baseline (rear 0 A)       body accel RMS = %.3f m/s^2, rear tyre RMS = %.4f m\n', ...
    rb, rms_of(base.tyreR));
for j = 1:numel(taus)
    out = run_sim(p, tg, zf, zfm, zr, zrm, 1, taus(j));
    r = rms_of(out.acc);
    fprintf('Rear skyhook tau = %4.1f ms  body accel RMS = %.3f m/s^2 (%+.1f %%), rear tyre RMS = %.4f m\n', ...
        1000*taus(j), r, 100*(r/rb - 1), rms_of(out.tyreR));
end

function out = run_sim(p, tg, zf, zfm, zr, zrm, usesky, tau)
% Fixed-step RK4 half-car. Rear coil current follows the skyhook command through
% a first-order lag tau. The front damper is passive.
dt = tg(2) - tg(1);
N  = numel(tg) - 1;
S  = zeros(N+1, 8);
ACC = zeros(N,1);
s  = zeros(8,1);
ie = 0;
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
    if tau > 0
        ie = ic + (ie - ic)*exp(-dt/tau);   % exact first-order coil lag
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
end