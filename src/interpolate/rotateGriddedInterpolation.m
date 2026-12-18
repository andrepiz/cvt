function V = rotateGriddedInterpolation(F, lonA, latA, dcm_A2B)
%ROTATEGRIDDEDINTERPOLATION Query a B-frame field at A-frame directions.
%   F has grid vectors {latB, lonB} in radians and is queried as
%   F(latB, lonB). lonA and latA are arrays of the same size in radians.
%   dcm_A2B rotates an A-frame direction into B. V retains the query shape.

sz = size(lonA);
n = numel(lonA);
dir_A = cart_coord_fast([ones(1,n); lonA(:).'; latA(:).']);
sph_B = sph_coord_fast(dcm_A2B * dir_A);
lonB = sph_B(2,:);
latB = sph_B(3,:);

% atan2 returns [-pi, pi]. Use the equivalent longitude if the map
% represents that direction on another branch, such as [0, 2*pi].
lonGrid = F.GridVectors{2};
outside = find(lonB < lonGrid(1) | lonB > lonGrid(end));
equivalent = lonGrid(1) + mod(lonB(outside) - lonGrid(1), 2*pi);
covered = equivalent <= lonGrid(end);
lonB(outside(covered)) = equivalent(covered);

V = reshape(F(latB, lonB), sz);
end
