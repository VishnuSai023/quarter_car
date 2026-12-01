function animate_manual()
% Half-car hatchback, manual control.
% Fixes: mass changes the rest height (static sag from weight and springs);
% moving the coil slider switches to manual mode; damping bar and readout show
% the eddy damping for the current coil current.
% Self-contained: run by typing animate_manual in the project folder.
clear; clc; close all;

% ---- parameters ----
p.M  = 2500;    p.I  = 1000;          % body mass kg, pitch inertia kg*m^2 (change p.M to make it heavier)
p.a  = 1.45;   p.b  = 1.25;          % CG to front and rear axle, m
p.L  = p.a + p.b;
p.ksF = 16000; p.ksR = 26000;        % soft front, firmer rear, N/m (assumed)
p.kt = 200000; p.mu  = 45;           % tyre stiffness N/m, unsprung mass kg per corner
p.cpF = 400;   p.cpR = 600;          % passive dampers, N*s/m (assumed)
p.cg = 2000;                         % groundhook gain, N*s/m (assumed)
p.Bpm = 0.20;  p.Bc = 0.04;          % magnet and coil field, T and T/A (assumed)
p.k  = 9375;   p.imax = 5;           % calibration constant, coil current limit A
g = 9.81;
tau = 5e-3;                          % rear coil lag, s
tp  = 0.030;                         % sensing delay, s
dt  = 1e-4;
Lr = 500; dx = 0.1; n0 = 0.1; Gd0 = 512e-6;
gain = 3;                            % motion exaggeration (sag is drawn at true scale)
r0 = 0.42;                           % wheel radius, drawing units
h0 = 2.0;                            % body CG height with no load, drawing units
modeNames = {'Manual coil current', 'Preview groundhook (auto)', 'Passive (coil 0 A)'};

% ---- static sag from weight and springs (drawn at true scale) ----
Wf = p.M*g*p.b/p.L;                  % static front axle load, N
Wr = p.M*g*p.a/p.L;                  % static rear axle load, N
sagF = Wf/p.ksF;                     % front spring compression, m
sagR = Wr/p.ksR;                     % rear spring compression, m
sagCG = (sagF*p.b + sagR*p.a)/p.L;   % CG sag, m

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

% ---- figure and controls ----
fig = figure('Color','w','Name','Half-car hatchback, manual control', ...
    'NumberTitle','off','Position',[80 80 1080 740]);
ax = axes('Parent',fig,'Position',[0.02 0.19 0.96 0.80]);
hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');
xlim(ax,[-3 3]); ylim(ax,[-0.3 3.4]);

uicontrol(fig,'Style','text','String','Mode','Units','normalized', ...
    'Position',[0.02 0.11 0.06 0.04],'BackgroundColor','w','FontSize',10,'HorizontalAlignment','left');
hMode = uicontrol(fig,'Style','popupmenu','String',modeNames,'Value',1, ...
    'Units','normalized','Position',[0.08 0.11 0.24 0.04],'FontSize',10);
uicontrol(fig,'Style','text','String','Coil current (manual)','Units','normalized', ...
    'Position',[0.34 0.11 0.16 0.04],'BackgroundColor','w','FontSize',10,'HorizontalAlignment','left');
hI = uicontrol(fig,'Style','slider','Min',0,'Max',p.imax,'Value',0, ...
    'Units','normalized','Position',[0.50 0.12 0.20 0.03], ...
    'Callback',@(~,~) set(hMode,'Value',1));          % moving the slider selects manual mode
hITxt = uicontrol(fig,'Style','text','String','0.00 A','Units','normalized', ...
    'Position',[0.71 0.11 0.08 0.04],'BackgroundColor','w','FontSize',10,'HorizontalAlignment','left');

uicontrol(fig,'Style','text','String','Car speed','Units','normalized', ...
    'Position',[0.02 0.05 0.06 0.04],'BackgroundColor','w','FontSize',10,'HorizontalAlignment','left');
hV = uicontrol(fig,'Style','slider','Min',10,'Max',30,'Value',20, ...
    'Units','normalized','Position',[0.08 0.06 0.24 0.03]);
hVTxt = uicontrol(fig,'Style','text','String','20 m/s','Units','normalized', ...
    'Position',[0.33 0.05 0.08 0.04],'BackgroundColor','w','FontSize',10,'HorizontalAlignment','left');
set(hV,'Callback',@(src,~) onSpeed(src, hVTxt, fig));

uicontrol(fig,'Style','text','String','Playback','Units','normalized', ...
    'Position',[0.42 0.05 0.07 0.04],'BackgroundColor','w','FontSize',10,'HorizontalAlignment','left');
hS = uicontrol(fig,'Style','slider','Min',0.05,'Max',3,'Value',1, ...
    'Units','normalized','Position',[0.50 0.06 0.20 0.03]);
hSTxt = uicontrol(fig,'Style','text','String','1.00 x real time','Units','normalized', ...
    'Position',[0.71 0.05 0.14 0.04],'BackgroundColor','w','FontSize',10,'HorizontalAlignment','left');

uicontrol(fig,'Style','pushbutton','String','Restart','Units','normalized', ...
    'Position',[0.88 0.05 0.10 0.08],'FontSize',10, ...
    'Callback',@(~,~) setappdata(fig,'reset',true));
setappdata(fig,'reset',false);

% ---- drawing objects ----
hRoad  = plot(ax, zeros(1,500), zeros(1,500), 'k', 'LineWidth', 2);
hBody  = patch(ax, zeros(1,7), zeros(1,7), [0.85 0.9 1], 'EdgeColor','b', 'LineWidth',1.5);
hWin   = patch(ax, zeros(1,4), zeros(1,4), [0.7 0.88 1], 'EdgeColor','none');
hTyreF = patch(ax, zeros(1,60), zeros(1,60), [0.22 0.22 0.22], 'EdgeColor','none');
hRimF  = patch(ax, zeros(1,60), zeros(1,60), [0.82 0.82 0.86], 'EdgeColor','none');
hSpkF  = plot(ax, 0, 0, 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2);
hTyreR = patch(ax, zeros(1,60), zeros(1,60), [0.22 0.22 0.22], 'EdgeColor','none');
hRimR  = patch(ax, zeros(1,60), zeros(1,60), [0.82 0.82 0.86], 'EdgeColor','none');
hSpkR  = plot(ax, 0, 0, 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2);
hSprF  = plot(ax, 0, 0, 'Color', [0.4 0.4 0.4], 'LineWidth', 1.5);
hSprR  = plot(ax, 0, 0, 'Color', [0.4 0.4 0.4], 'LineWidth', 1.5);
hDamF  = plot(ax, 0, 0, 'Color', [0.4 0.4 0.4], 'LineWidth', 6);
hDamR  = plot(ax, 0, 0, 'b', 'LineWidth', 6);
hArrow = plot(ax, 0, 0, 'k', 'LineWidth', 2);
hHead  = plot(ax, 0, 0, 'kv', 'MarkerFaceColor', 'k');
hLblBody = text(ax, 0, 0, '', 'HorizontalAlignment','center', 'FontSize',10, 'FontWeight','bold');
hLblF  = text(ax, 0, 0, '', 'FontSize',9);
hLblR  = text(ax, 0, 0, '', 'FontSize',9, 'HorizontalAlignment','right');
hInfo  = text(ax, -2.95, 3.35, '', 'FontSize',9, 'VerticalAlignment','top');

% damping bar: background (grey) and filled part (colour = coil current)
hBarBg = patch(ax, [1.2 2.8 2.8 1.2], [2.55 2.55 2.75 2.75], [0.9 0.9 0.9], 'EdgeColor','k');
hBarFill = patch(ax, [1.2 1.2 1.2 1.2], [2.55 2.55 2.75 2.75], [0 0 1], 'EdgeColor','none');
hBarTxt = text(ax, 1.2, 2.85, '', 'FontSize',9, 'FontWeight','bold');

% ---- state ----
t = 0; s = zeros(8,1); ie = 0; accNow = 0; Fe = 0; ce = 0;
q_ = linspace(0, 2*pi, 60);
xs = linspace(-3, 3, 500);

% ---- main loop ----
while ishandle(fig)
    if getappdata(fig,'reset')
        t = 0; s = zeros(8,1); ie = 0;
        setappdata(fig,'reset',false);
    end
    mode    = get(hMode,'Value');
    manualI = get(hI,'Value');
    v       = get(hV,'Value');
    spd     = get(hS,'Value');
    set(hITxt,'String',sprintf('%.2f A',manualI));
    set(hSTxt,'String',sprintf('%.2f x real time',spd));
    set(hVTxt,'String',sprintf('%d m/s',round(v)));
    tl   = p.L/v - tp;                  % preview lead, s
    Tend = Lr/v;                        % road length in time, s
    nSub = max(1, round(spd*0.02/dt));  % steps per frame

    for k = 1:nSub
        vbr = s(2) + p.b*s(4);
        vur = s(8);
        vr  = vbr - vur;
        switch mode
            case 1
                ic = manualI;
            case 2
                xp    = v*(t + tl) - p.L;
                vroad = v*(zroad(xp + 0.1) - zroad(xp))/0.1;
                ic    = cur_from_c(ghcmd(vroad, vr, p), p);
            otherwise
                ic = 0;
        end
        ie  = ic + (ie - ic)*exp(-dt/tau);
        ce  = p.k*(p.Bpm + p.Bc*ie)^2;
        ctF = p.cpF;
        ctR = p.cpR + ce;
        Fe  = ce*vr;
        zf0 = zroad(v*t);            zfh = zroad(v*(t + dt/2));       zf1 = zroad(v*(t + dt));
        zr0 = zroad(v*t - p.L);      zrh = zroad(v*(t + dt/2) - p.L); zr1 = zroad(v*(t + dt) - p.L);
        [d1, a1] = fdyn(s,           zf0, zr0, ctF, ctR, p);
        [d2, ~ ] = fdyn(s + dt/2*d1, zfh, zrh, ctF, ctR, p);
        [d3, ~ ] = fdyn(s + dt/2*d2, zfh, zrh, ctF, ctR, p);
        [d4, ~ ] = fdyn(s + dt*d3,   zf1, zr1, ctF, ctR, p);
        s = s + dt/6*(d1 + 2*d2 + 2*d3 + d4);
        t = t + dt;
        accNow = a1;
        if t >= Tend
            t = 0; s = zeros(8,1); ie = 0;
        end
    end

    % ---- geometry ----
    zb  = s(1);  th = s(3);  zuf = s(5);  zur = s(7);
    thd = gain*th;
    yCG = h0 - sagCG + gain*zb;         % rest height lowered by static sag

    % road under the car
    set(hRoad, 'XData', xs, 'YData', gain*zroad(v*t - p.L + xs + p.b));

    % hatchback body (body coordinates, origin at CG)
    bxL = [-p.b-0.55, p.a+0.55, p.a+0.60, p.a-0.25, p.a-0.90, -p.b+0.10, -p.b-0.55];
    byL = [-0.45, -0.45, -0.15, 0.10, 0.55, 0.55, 0.10];
    [X, Y] = toW(bxL, byL, thd, yCG);
    set(hBody, 'XData', X, 'YData', Y);
    [X, Y] = toW([p.a-0.30 p.a-0.82 -p.b+0.15 -p.b+0.15], [0.12 0.48 0.48 0.12], thd, yCG);
    set(hWin, 'XData', X, 'YData', Y);

    % wheels: centres at the axles, bottom on the road
    ycF = gain*zuf + r0;   ycR = gain*zur + r0;
    set(hTyreF, 'XData', p.a  + r0*cos(q_),     'YData', ycF + r0*sin(q_));
    set(hRimF,  'XData', p.a  + 0.6*r0*cos(q_), 'YData', ycF + 0.6*r0*sin(q_));
    set(hTyreR, 'XData', -p.b + r0*cos(q_),     'YData', ycR + r0*sin(q_));
    set(hRimR,  'XData', -p.b + 0.6*r0*cos(q_), 'YData', ycR + 0.6*r0*sin(q_));
    ph = v*t/r0;
    [XF, YF] = spokes(p.a,  ycF, r0, ph);
    [XR, YR] = spokes(-p.b, ycR, r0, ph);
    set(hSpkF, 'XData', XF, 'YData', YF);
    set(hSpkR, 'XData', XR, 'YData', YR);

    % springs and dampers from wheel top to body underside
    yTopF = ycF + sqrt(r0^2 - 0.30^2);
    yTopR = ycR + sqrt(r0^2 - 0.30^2);
    [XsF, YsF] = toW(p.a-0.30, -0.35, thd, yCG);
    [XdF, YdF] = toW(p.a+0.30, -0.35, thd, yCG);
    [XsR, YsR] = toW(-p.b-0.30, -0.35, thd, yCG);
    [XdR, YdR] = toW(-p.b+0.30, -0.35, thd, yCG);
    [xz, yz] = zigP(p.a-0.30, yTopF, XsF, YsF);  set(hSprF, 'XData', xz, 'YData', yz);
    [xz, yz] = zigP(-p.b-0.30, yTopR, XsR, YsR); set(hSprR, 'XData', xz, 'YData', yz);
    set(hDamF, 'XData', [p.a+0.30 XdF], 'YData', [yTopF YdF]);
    cc = min(max(ie/p.imax, 0), 1);
    set(hDamR, 'XData', [-p.b+0.30 XdR], 'YData', [yTopR YdR], 'Color', [cc 0 1-cc]);

    % weight arrow and label above the roof
    [xa, ya] = toW(0, 1.10, thd, yCG);
    [xb, yb] = toW(0, 0.75, thd, yCG);
    set(hArrow, 'XData', [xa xb], 'YData', [ya yb]);
    set(hHead,  'XData', xb, 'YData', yb);
    [xl, yl] = toW(0, 1.25, thd, yCG);
    set(hLblBody, 'Position', [xl yl 0], 'String', ...
        sprintf('Sprung mass %d kg = %d N', p.M, round(p.M*g)));
    set(hLblF, 'Position', [p.a + r0 + 0.08, ycF + 0.10, 0], 'String', sprintf('m_u %d kg', p.mu));
    set(hLblR, 'Position', [-p.b - r0 - 0.08, ycR + 0.10, 0], 'String', sprintf('m_u %d kg', p.mu));

    % damping bar: rear eddy damping as a fraction of its 1500 N*s/m maximum
    ceBar = p.k*(p.Bpm + p.Bc*ie)^2;
    frac  = min(max(ceBar/(p.k*(p.Bpm + p.Bc*p.imax))^1, 0), 1);
    xFill = 1.2 + 1.6*frac;
    set(hBarFill, 'XData', [1.2 xFill xFill 1.2], 'YData', [2.55 2.55 2.75 2.75], ...
        'FaceColor', [cc 0 1-cc]);
    set(hBarTxt, 'String', sprintf('Rear eddy damping %.0f N*s/m (total %.0f)', ceBar, p.cpR + ceBar));

    % readout
    travF = zb - p.a*th - zuf;
    travR = zb + p.b*th - zur;
    set(hInfo, 'String', sprintf([ ...
        'Mode: %s\n' ...
        'Sim time %.2f s of %.1f s road | car speed %d m/s | preview lead %.0f ms\n' ...
        'Rear coil %.2f A   eddy force %.0f N\n' ...
        'Body accel %+.2f m/s^2   pitch %+.2f deg   front travel %.1f mm   rear travel %.1f mm\n' ...
        'Static axle loads: front %d N, rear %d N   static sag %.0f mm'], ...
        modeNames{mode}, t, Tend, round(v), 1000*tl, ...
        ie, Fe, accNow, rad2deg(th), 1000*travF, 1000*travR, ...
        round(Wf), round(Wr), 1000*sagCG));

    drawnow limitrate;
    pause(0.01);
end
end

function onSpeed(src, txt, fig)
% Car speed changed: update the label and restart the road.
set(txt, 'String', sprintf('%d m/s', round(get(src,'Value'))));
setappdata(fig, 'reset', true);
end

function [X, Y] = toW(lx, ly, thd, yCG)
% Body coordinates to world: rotate by pitch about the CG, then raise to yCG.
X = lx*cos(thd) + ly*sin(thd);
Y = -lx*sin(thd) + ly*cos(thd) + yCG;
end

function [xz, yz] = zigP(x1, y1, x2, y2)
% Zigzag spring from (x1,y1) to (x2,y2).
xz = linspace(x1, x2, 12) + 0.05*[0 (-1).^(1:10) 0];
yz = linspace(y1, y2, 12);
end

function [X, Y] = spokes(xc, yc, r, ph)
% Four spokes from hub to 60% of radius, separated by NaN.
X = []; Y = [];
for k = 0:3
    a = ph + k*pi/2;
    X = [X, xc, xc + 0.6*r*cos(a), NaN];
    Y = [Y, yc, yc + 0.6*r*sin(a), NaN];
end
end

function [d, acc] = fdyn(s, zf, zr, ctF, ctR, p)
% Half-car equations of motion (deviations from static position).
zb = s(1); vb = s(2); th = s(3); w = s(4);
zuf = s(5); vuf = s(6); zur = s(7); vur = s(8);
zbf = zb - p.a*th;  vbf = vb - p.a*w;
zbr = zb + p.b*th;  vbr = vb + p.b*w;
Sf = p.ksF*(zbf - zuf) + ctF*(vbf - vuf);
Sr = p.ksR*(zbr - zur) + ctR*(vbr - vur);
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