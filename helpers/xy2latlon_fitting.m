function [dlat,dlon] = xy2latlon_fitting(x,y,lat0lon0rot)
% Calculates lat & long from cartesian coordinates assuming spherical earth
% Hardwired for Axial Seamount with origin at AXCC1 unless 3rd argument provided with reference lat, lon and rotation 
% rotation is defined as anticlockwise degrees to get from lat/lon to x/y
%
% Usage
%     [dlat,dlon] = xy2latlon(x,y,lat0lon0rot)

if nargin<3
  dlato = 45.9547;
  dlono = -130.0089;
  rota = 0;
else
  dlato = lat0lon0rot(1);
  dlono = lat0lon0rot(2);
  rota = lat0lon0rot(3);
end
xltkm = 1.8532*60;
xlnkm = xltkm*cosd(dlato);

% Rotate
snr=sind(rota);
csr=cosd(rota);
ty=csr*y+snr*x;
tx=csr*x-snr*y;

% Scale and add to origin location
dlat = ty / xltkm + dlato;
dlon = tx / xlnkm + dlono;
