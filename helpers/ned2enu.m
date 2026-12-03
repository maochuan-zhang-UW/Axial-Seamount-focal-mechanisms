function vector = ned2enu(vector)
% function vector = ned2enu(vector)
% Convert coordinates x=north, y=east, z=down
% to coordinates x=E, y=N, z=Up.

vector = [vector(:,2) vector(:,1) -vector(:,3)];
