function preview_seeds()
% Three-seed check of rear controllers with front-sensor preview.
% Same parameters, coil lag 5 ms, sensing delay 30 ms, preview lead 105 ms.
% Self-contained: run by typing preview_seeds in the project folder.
clear; clc; close all;

seeds  = [1 2 3];
modes  = {'base', 'sky', 'skyff', 'gh', 'ghpv'};
labels = {'Baseline (rear 0 A)      ', 'Rear skyhook             ','Skyhook + preview ff     ', 'Rear groundhook        ', 'Groundhook + preview     '};

% results(seed, mode) = [body accel RMS, rear tyre RMS]
res = zeros(numel(seeds), numel(modes), 2);

for s = 1:numel(seeds)
    [p, tg, zf, zfm, zr, zrm, zroad, tau, tp, tl] = setup(seeds(s));
    for m = 1:numel(modes)
        out = run_sim(p, tg, zf, zfm, zr, zrm, zroad, modes{m}, tau, tp, tl);
        res(s, m, 1) = rms_of(out.acc);
        res(s, m, 2) = rms_of(out.tyreR);
    end
end

fprintf('Coil lag %.0f ms, sensing delay %.0f ms, preview lead %.0f ms\n', ...
    1000*tau, 1000*tp, 1000*tl);
for s = 1:numel(seeds)
    fprintf('\nSeed %d\n', seeds(s));
    rb = res(s,1,1);  tb = res(s,1,2);
    for m = 1:numel(modes)
        fprintf('  %s body %+6.1f %%   rear tyre %+6.1f %%\n', labels{m}, 100*(res(s,m,1)/rb - 1), 100*(res(s,m,2)/tb - 1));
    end
end

fprintf('\nMean over seeds (vs baseline of each seed)\n');
for m = 2:numel(modes)
    db = 100*(res(:,m,1)./res(:,1,1) - 1);
    dt = 100*(res(:,m,2)./res(:,1,2) - 1);
    fprintf('  %s body %+6.1f %% (range %+5.1f to %+5.1f)   tyre %+6.1f %%\n', labels{m}, mean(db), min(db), max(db), mean(dt));
end
end

function [p, tg, zf, zfm, zr, zrm, zroad, tau, tp, tl] = setup(seed)
p.M  = 800;    p.I  = 1000;
p.a  = 1.35;   p.b  = 1.35;
p.ks = 25000;  p.kt = 200000;
p.mu = 45;     p.cp = 500;
p.csky = 2000; p.cg = 2000;
p.Bpm = 0.20;  p.Bc = 0.04;
p.k  = 9375;   p.imax = 5;
p.v  = 20;     p.L  = p.a + p.b;
Lr = 500; dx = 0.1; n0 = 0.1; Gd0 = 512e-6; dt = 1e-4;
tau = 5e-3;
tp  = 0.030;
tl  = p.L/p.v - tp;

rng(seed);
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

tg  = (0:round(Lr/p.v/dt))'*dt;
zf  = zroad(p.v*tg);
zfm = zroad(p.v*(tg(1:end-1) + dt/2));
zr  = zroad(p.v*tg - p.L);
zrm = zroad(p.v*(tg(1:end-1) + dt/2) - p.L);
end

function out = run_sim(p, tg, zf, zfm, zr, zrm, zroad, mode, tau, ~, tl)
dt = tg(2) - tg(1);
N  = numel(tg) - 1;
S  = zeros(N+1, 8);
ACC = zeros(N,1);
s  = zeros(8,1);
ie = 0;
S(1,:) = s.';
for k = 1:N
    t   = tg(k);
    vbr = s(2) + p.b*s(4);
    vur = s(8);
    vr  = vbr - vur;
    xp  = p.v*(t + tl) - p.L;
    vroad = p.v*(zroad(xp + 0.1) - zroad(xp))/0.1;
    switch mode
        case 'base'
            ic = 0;
        case 'sky'
            ic = cur_from_c(skycmd(vbr, vr, p), p);
        case 'skyff'
            ic = cur_from_c(skycmd(vbr, vbr - vroad, p), p);
        case 'gh'
            ic = cur_from_c(ghcmd(vur, vr, p), p);
        case 'ghpv'
            ic = cur_from_c(ghcmd(vroad, vr, p), p);
    end
    if tau > 0
        ie = ic + (ie - ic)*exp(-dt/tau);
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

function ct = ghcmd(vu, vr, p)
if vu*vr < 0 && abs(vr) > 1e-3
    ct = -p.cg*vu/vr;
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