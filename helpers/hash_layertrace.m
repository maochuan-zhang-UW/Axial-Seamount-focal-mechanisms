function [dx, dt, irtr] = hash_layertrace(p, h, utop, ubot)
%HASH_LAYERTRACE  Travel time and range offset for one layer.
%
%   Direct port of LAYERTRACE from HASH's vel_subs.f, with imth = 3, the
%   interpolation MK_TABLE uses:  v(z) = a*exp(-b*z).
%
%   Input   p     horizontal slowness (ray parameter)
%           h     layer thickness
%           utop  slowness at the top of the layer
%           ubot  slowness at the bottom
%
%   Output  dx    range offset
%           dt    travel time
%           irtr  -1 zero-thickness layer
%                  0 ray turned above the layer
%                  1 ray passed through
%                  2 ray turned within the layer, one segment counted

if h == 0                       % zero thickness
    dx = 0; dt = 0; irtr = -1;
    return
end

u = utop;
y = u - p;
if y <= 0                       % complex vertical slowness
    dx = 0; dt = 0; irtr = 0;
    return
end

q  = y * (u + p);
qs = sqrt(q);
qr = atan2(qs, p);              % imth = 3

b = -log(ubot / utop) / h;

if b == 0                       % constant-velocity layer
    b    = 1 / h;
    etau = qs;
    ex   = p / qs;
    irtr = 1;
else
    % integral at the upper limit, 1/b factored out until the end
    etau = qs - p * qr;
    ex   = qr;

    u = ubot;                   % check the lower limit for a turning point
    if u <= p
        irtr = 2;               % turns inside the layer: no bottom contribution
    else
        irtr = 1;
        q    = (u - p) * (u + p);
        qs   = sqrt(q);
        qr   = atan2(qs, p);
        etau = etau - qs + p * qr;
        ex   = ex - qr;
    end
end

dx   = ex / b;
dtau = etau / b;
dt   = dtau + p * dx;           % convert tau to t
end
