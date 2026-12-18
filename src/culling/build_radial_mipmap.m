function mipmap = build_radial_mipmap(dem, Rsph, resolution)
%BUILD_RADIAL_MIPMAP Build one coarse min/max level for a radial DEM.
%   MIPMAP = BUILD_RADIAL_MIPMAP(DEM, RSPH, [NLAT NLON]) uses a global or
%   regional griddedInterpolant with grid order latitude, longitude in radians.
%   Tiles cover the DEM coordinates reachable by CVT's atan2 queries.
%   RSPH and the displacement values must use the same length units.
%   The default resolution is [32 64] coarse tiles. An empty result means
%   the map is unsupported and the caller should use ordinary ray marching.
%
%   Rebuild when the displacement map or reference radius changes.

if nargin < 3
    resolution = [32 64];
end
validateattributes(resolution,{'numeric'},{'real','finite','positive','integer','vector','numel',2});
resolution = double(reshape(resolution,1,2));
mipmap = [];
if ~isscalar(Rsph) || ~isreal(Rsph) || ~isfinite(Rsph) || Rsph <= 0 || ...
        ~isa(dem,'griddedInterpolant') || ~isscalar(dem) || ...
        ~strcmp(dem.Method,'linear') || ~strcmp(dem.ExtrapolationMethod,'none')
    return
end

grid = dem.GridVectors;
if numel(grid) ~= 2
    return
end
lat = double(grid{1}(:).');
lon = double(grid{2}(:).');
values = dem.Values;
if ~isreal(values) || ~isequal(size(values),[numel(lat),numel(lon)]) || ...
        numel(lat)<2 || numel(lon)<2 || any(~isfinite(lat)) || any(~isfinite(lon)) || ...
        any(diff(lat)<=0) || any(diff(lon)<=0)
    return
end

% Match the angle convention of the stock marcher. Clipping the supported
% domain keeps any extra grid samples outside it from adding coarse tiles.
latLimits = [max(-pi/2,lat(1)),min(pi/2,lat(end))];
lonLimits = [max(-pi,lon(1)),min(pi,lon(end))];
if latLimits(1)>=latLimits(2) || lonLimits(1)>=lonLimits(2)
    return
end
latEdges = linspace(latLimits(1),latLimits(2),resolution(1)+1);
lonEdges = linspace(lonLimits(1),lonLimits(2),resolution(2)+1);
if any(diff(latEdges)<=0) || any(diff(lonEdges)<=0)
    return
end
% Include the nodes of every intersecting fine cell, plus a neighboring
% node at the lower edge to guard against angular binning roundoff.
latCells = discretize(latEdges,lat);
lonCells = discretize(lonEdges,lon);
minimum = zeros(resolution);
maximum = zeros(resolution);
targetElements = 2^19;
for j = 1:resolution(2)
    jFirst = max(1,lonCells(j)-1);
    jLast = lonCells(j+1)+1;
    for i = 1:resolution(1)
        iFirst = max(1,latCells(i)-1);
        iLast = latCells(i+1)+1;
        rowsPerBlock = min(iLast-iFirst+1,targetElements);
        colsPerBlock = floor(targetElements/rowsPerBlock);
        lo = inf;
        hi = -inf;
        for col = jFirst:colsPerBlock:jLast
            cols = col:min(jLast,col+colsPerBlock-1);
            for row = iFirst:rowsPerBlock:iLast
                rows = row:min(iLast,row+rowsPerBlock-1);
                % Keep the input precision and promote only the extrema.
                tile = values(rows,cols);
                tileMin = min(tile,[],'all','includemissing');
                tileMax = max(tile,[],'all','includemissing');
                if ~isfinite(tileMin) || ~isfinite(tileMax)
                    return
                end
                lo = min(lo,double(tileMin));
                hi = max(hi,double(tileMax));
            end
        end
        minimum(i,j) = lo;
        maximum(i,j) = hi;
    end
end

base = double(Rsph);
if any(base+minimum < 0,'all') || any(~isfinite(base+maximum),'all')
    return
end
scale = max(base,max(abs(minimum),abs(maximum)));
if isa(values,'single') || isa(Rsph,'single')
    pad = 32*double(eps(single(scale)));
else
    pad = 32*eps(scale);
end
if any(~isfinite(pad),'all')
    return
end
mipmap = struct('radiusMin',base+minimum-pad,'radiusMax',base+maximum+pad, ...
    'latEdges',latEdges,'lonEdges',lonEdges,'baseRadius',base,'demGrid',{grid}, ...
    'latSin',sin(latEdges),'latCos',cos(latEdges), ...
    'lonSin',sin(lonEdges),'lonCos',cos(lonEdges));
end
