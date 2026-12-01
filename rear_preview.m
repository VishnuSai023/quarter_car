function rear_preview()
% Step 2: half-car, rear eddy-current damper with ideal preview and skyhook.
% Front damper: passive only. Rear damper: eddy current (coil 0 to 5 A) with
% ideal skyhook (no lag). Baseline: same rear hardware with coil held at 0 A.
% Rear wheel sees the front road delayed by wheelbase / speed (ideal preview).
% Self-contained: run by typing rear_preview in the project folder.
clear; clc; close all;

% ---- parameters ----
p.M  = 800;    p.I  = 1000;         % body mass kg, pitch inertia kg*m^2 (assumed)
p.a  = 1.35;   p.b  = 1.35;         % CG to front and rear axle, m (wheelbase 2.7 m)
p.ks = 25000;  p.kt = 200000;       % suspension and tyre stiffness per corner, N/m
p.mu = 45;                          % unsprung mass per corner, kg
p.cp = 500;                         % passive damper per corner, N*s/m (assumed)
p.csky = 2000;                      % rear skyhook gain, N*s/m (assumed)
p.Bpm = 0.20; p.Bc = 0.04;          % magnet and coil field, T and T/A (assumed)
p.k  = 9375;  p.imax = 5;           % calibration constant, coil current limit A
p.v  = 20;    p.L  = p.a + p.b;     % speed m/s, wheelbase m
Lr = 500; dx = 0.1; n0 = 0.1; Gd0 = 512e-6; dt = 1e-4;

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

% ---- road under each tyre on the time grid ----
tg  = (0:round(Lr/p.v/dt))'*dt;
N   = numel(tg) - 1;
zf  = zroad(p.v*tg);
zfm = zroad(p.v*(tg(1:end-1) + dt/2));
zr  = zroad(p.v*tg - p.L);            % rear tyre sees the front road L/v later
zrm = zroad(p.v*(tg(1:end-1) + dt/2) - p.L);

% ---- run baseline (rear coil 0 A) and rear skyhook on the same road ----
base = run_sim(p, tg, zf, zfm, zr, zrm, 0);
ctl  = run_sim(p, tg, zf, zfm, zr, zrm, 1);

rb = rms_of(base.acc);  rc = rms_of(ctl.acc);
fprintf('Baseline (rear 0 A)   body accel RMS = %.3f m/s^2, pitch RMS = %.3f deg\n', ...
    rb, rms_of(rad2deg(base.th)));
fprintf('Rear skyhook (ideal)  body accel RMS = %.3f m/s^2 (%+.1f %%), pitch RMS = %.3f deg\n', ...
    rc, 100*(rc/rb - 1), rms_of(rad2deg(ctl.th)));
fprintf('Front travel RMS: baseline = %.4f m, skyhook = %.4f m\n', ...
    rms_of(base.travF), rms_of(ctl.travF));
fprintf('Rear travel RMS:  baseline = %.4f m, skyhook = %.4f m\n', ...
    rms_of(base.travR), rms_of(ctl.travR));
fprintf('Rear tyre defl RMS: baseline = %.4f m, skyhook = %.4f m\n', ...
    rms_of(base.tyreR), rms_of(ctl.tyreR));

% ---- plots (every 10th point) ----
idx = 1:10:N;
figure;
subplot(3,1,1); hold on; grid on;
plot(tg(idx), base.acc(idx), 'Color', [0.6 0.6 0.6]);
plot(tg(idx), ctl.acc(idx), 'b');
ylabel('Body accel (m/s^2)'); legend('baseline', 'rear skyhook');
title('Half-car with rear eddy-current damper');
subplot(3,1,2); hold on; grid on;
plot(tg(idx), rad2deg(base.th(idx)), 'Color', [0.6 0.6 0.6]);
plot(tg(idx), rad2deg(ctl.th(idx)), 'b');
ylabel('Pitch (deg)');
subplot(3,1,3); grid on;
plot(tg(idx), ctl.cur(idx), 'r');
ylabel('Rear coil current (A)'); xlabel('time (s)');
end

function out = run_sim(p, tg, zf, zfm, zr, zrm, usesky)
% Fixed-step RK4. Rear damping is updated from the state at the start of each step.
dt = tg(2) - tg(1);
N  = numel(tg) - 1;
S  = zeros(N+1, 8);
ACC = zeros(N, 1); CUR = zeros(N, 1);
s  = zeros(8, 1);
S(1,:) = s.';
for k = 1:N
    vbr = s(2) + p.b*s(4);             % rear body attachment velocity
    vur = s(8);
    vr  = vbr - vur;                   % rear relative velocity
    if usesky
        ic = cur_from_c(skycmd(vbr, vr, p), p);
    else
        ic = 0;
    end
    ce  = p.k*(p.Bpm + p.Bc*ic)^2;     % rear eddy damping, N*s/m
    ctF = p.cp;                        % front: passive only
    ctR = p.cp + ce;                   % rear: passive plus eddy
    CUR(k) = ic;
    [d1, a1] = fdyn(s,           zf(k),   zr(k),   ctF, ctR, p);
    [d2, ~ ] = fdyn(s + dt/2*d1, zfm(k),  zrm(k),  ctF, ctR, p);
    [d3, ~ ] = fdyn(s + dt/2*d2, zfm(k),  zrm(k),  ctF, ctR, p);
    [d4, ~ ] = fdyn(s + dt*d3,   zf(k+1), zr(k+1), ctF, ctR, p);
    ACC(k) = a1;
    s = s + dt/6*(d1 + 2*d2 + 2*d3 + d4);
    S(k+1,:) = s.';
end
out.acc    = ACC;
out.cur    = CUR;
out.th     = S(:,3);
out.travF  = S(:,1) - p.a*S(:,3) - S(:,5);
out.travR  = S(:,1) + p.b*S(:,3) - S(:,7);
out.tyreR  = S(:,7) - zr;
out.tyreR  = out.tyreR(1:N);
end

function [d, acc] = fdyn(s, zf, zr, ctF, ctR, p)
% Half-car equations of motion. Returns the state derivative and CG acceleration.
zb = s(1); vb = s(2); th = s(3); w = s(4);
zuf = s(5); vuf = s(6); zur = s(7); vur = s(8);
zbf = zb - p.a*th;  vbf = vb - p.a*w;
zbr = zb + p.b*th;  vbr = vb + p.b*w;
Sf = p.ks*(zbf - zuf) + ctF*(vbf - vuf);   % front suspension force, N
Sr = p.ks*(zbr - zur) + ctR*(vbr - vur);   % rear suspension force, N
Ff = -Sf;  Fr = -Sr;                       % upward forces on the body, N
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
% Skyhook damping target, N*s/m. Applied to the rear body point.
if vs*vr > 0 && abs(vr) > 1e-3
    ct = p.csky*vs/vr;
else
    ct = 0;
end
end

function i = cur_from_c(ct, p)
% Coil current for a damping target, clipped to 0 to imax.
% Targets below the magnet floor (p.k*Bpm^2 = 375 N*s/m) saturate at 0 A.
i = (sqrt(max(ct, 0)/p.k) - p.Bpm)/p.Bc;
i = min(max(i, 0), p.imax);
end

function r = rms_of(x)
r = sqrt(mean(x(:).^2));
end