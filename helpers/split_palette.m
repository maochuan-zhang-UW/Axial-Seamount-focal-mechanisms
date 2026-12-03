function p = split_palette(name)
% Colour options for the split Figure 1 (Figure01_Setting_split.m and
% Figure02_Seismicity_split.m). name = '' reproduces the V15 colours; 'A', 'B'
% and 'C' are the options. Blue, red and green stay reserved for fault type
% (Figure 4 onward), so none of the options uses them for anything else.
%
%   A  grey seafloor, amber-to-brown depth scale
%   B  blue seafloor, pink-to-purple depth scale
%   C  batlow-like scale for seafloor and depth. The anchors are typed in by
%      hand, so this approximates batlow rather than being the official table.
%
% Depth ramps run shallow -> deep and bathymetry ramps deep -> shallow. Dark is
% deep in every ramp. Depth ramps stop short of white, because the seismicity is
% drawn on a white ground.

p.name = name;
p.isBase = isempty(name);
if p.isBase
    p.suffix = '';
else
    p.suffix = ['_opt' name];
end

% Used by A, B and C alike
p.fissure2     = [0.10 0.10 0.10];
p.amcLine      = [0.10 0.10 0.10];
p.sLabel       = [0 0 0];
p.mapLabel     = [0 0 0];
p.box          = [0 0 0];
p.boxWidth     = 1.5;
p.vent         = [1 1 1];
p.trace        = [0 0 0];
p.highlightOth = [0 0 0];
p.highlightOne = [1 1 1];
p.histFace     = [0.55 0.55 0.55];
p.meanLine     = [0 0 0];
p.sectionDot   = [0.55 0.55 0.55];
p.big          = [0.95 0.65 0.10];
p.amcSection   = [0 0 0];
p.greyGlobe    = true;
p.lavaAlpha    = 0.85;

batlow = hex2rgb({'011959','103F60','1C5A62','3C6D56','687B3E', ...
                  '9D8B2F','D29343','F8A17B','FDB7BC','FACCFA'});   % deep -> shallow

switch name
    case ''
        % V15 colours. The figure scripts branch on isBase for marks that change
        % form, such as the depth-coloured section dots.
        p.fissure2 = [0.20 0.20 0.20];
        p.amcLine  = [0.05 0.15 0.45];
        p.sLabel   = [0.02 0.10 0.40];
        p.mapLabel = [1 1 1];
        p.box = [0 0 1];  p.boxWidth = 2;
        p.vent = [0.85 0.10 0.85];
        p.trace = [1 0 0];
        p.highlightOth = [0 0 1];  p.highlightOne = [1 0 0];
        p.histFace = [0 0 1];  p.meanLine = [1 0 0];
        p.big = [1.00 0.90 0.10];  p.amcSection = [1 0 0];
        p.greyGlobe = false;
        p.lavaAlpha = 0.5;
        p.lava1998 = [0.5 0 0];  p.lava2011 = [0 0 0.9];  p.lava2015 = [0 0.5 0];
        p.funnel = [0.65 0.10 0.10];  p.funnelTxt = p.funnel;
        p.botpt = [0.95 0.50 0.05];
        p.depthRamp = flipud(summer(256));
        p.amcRamp = interp1([0 1], [0.08 0.30 0.70; 0.86 0.91 0.98], linspace(0, 1, 64));
        p.bathyRamp = [];
        p.panelBHypso = false;
        p.amcClim = [1.0 2.5];
    case 'A'
        p.lava1998 = hex2rgb({'8C5A2B'});
        p.lava2011 = hex2rgb({'7B5AA6'});
        p.lava2015 = hex2rgb({'E3C21A'});
        p.funnel = hex2rgb({'00838F'});  p.funnelTxt = p.funnel;
        p.botpt  = hex2rgb({'00838F'});
        p.depthRamp = ramp(hex2rgb({'FEC44F','FE9929','EC7014','CC4C02','993404','662506'}));
        p.bathyRamp = ramp([0.40 0.40 0.40; 0.96 0.96 0.96]);
        p.panelBHypso = true;
    case 'B'
        p.lava1998 = hex2rgb({'D95F02'});
        p.lava2011 = hex2rgb({'7B3294'});
        p.lava2015 = hex2rgb({'F2C230'});
        p.funnel = hex2rgb({'F2C230'});  p.funnelTxt = hex2rgb({'7A5C00'});
        p.botpt  = hex2rgb({'00796B'});
        p.depthRamp = ramp(hex2rgb({'FA9FB5','F768A1','DD3497','AE017E','7A0177','49006A'}));
        p.bathyRamp = ramp([0.10 0.25 0.50; 0.45 0.65 0.82; 0.86 0.93 0.98]);
        p.panelBHypso = true;
    case 'C'
        p.lava1998 = hex2rgb({'3B1F0B'});
        p.lava2011 = hex2rgb({'5B2A86'});
        p.lava2015 = hex2rgb({'19C3C3'});
        p.funnel = hex2rgb({'D81B60'});  p.funnelTxt = p.funnel;
        p.botpt  = hex2rgb({'D81B60'});
        r = ramp(batlow);
        p.depthRamp = flipud(r(1:round(0.80*256), :));   % trimmed: pale pink vanishes on white
        p.bathyRamp = r;
        % Grey under the AMC: the AMC already uses this scale, so a batlow seafloor
        % beneath it would put two variables in one set of colours.
        p.panelBHypso = false;
    otherwise
        error('unknown colour option %s', name);
end

% Options share one scale: the same colour is the same depth in Figures 1b and 2a.
if ~p.isBase
    p.amcRamp = p.depthRamp;
    p.amcClim = [0 2.5];
end
end

function r = ramp(anchors)
r = interp1(linspace(0, 1, size(anchors, 1)), anchors, linspace(0, 1, 256));
end

function c = hex2rgb(h)
c = zeros(numel(h), 3);
for k = 1:numel(h)
    c(k,:) = [hex2dec(h{k}(1:2)) hex2dec(h{k}(3:4)) hex2dec(h{k}(5:6))] / 255;
end
end
