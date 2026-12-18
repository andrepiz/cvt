function [lon1_CSF, lon2_CSF, lat1_CSF, lat2_CSF] = sample_sphere_morphology( ...
    nlon, nlat, lon_lims, lat_lims, F, dcm_CSF2IAU, densityRatio, flag_plot)
%SAMPLE_SPHERE_MORPHOLOGY Sample CSF sectors using native DEM gradients.
%   LON_LIMS and LAT_LIMS are increasing CSF bounds in radians. Use
%   unwrapped longitude bounds for a region that crosses the seam.
%   F is an ABRAM griddedInterpolant queried as F(lat_IAU, lon_IAU).
%   An empty F returns uniform sectors. Each output is a row vector.
%
%   DENSITYRATIO sets the peak angular density relative to flat terrain
%   (default 20). NPROBE is the number of midpoint probes [longitude,
%   latitude] over the CSF window (default [nlon, nlat]). Increase NPROBE
%   to detect narrower features without increasing the sector count.
%
%   Set flag_plot=true to display the DEM, slope, and realized sampling
%   density relative to uniform sectors. The default is false.

arguments
    nlon (1,1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBePositive}
    nlat (1,1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBePositive}
    lon_lims (1,2) double {mustBeReal, mustBeFinite}
    lat_lims (1,2) double {mustBeReal, mustBeFinite}
    F
    dcm_CSF2IAU (3,3) double {mustBeReal, mustBeFinite}
    densityRatio (1,1) double {mustBeReal, mustBeFinite, mustBeGreaterThanOrEqual(densityRatio, 1)} = 20
    flag_plot (1,1) logical = false
end

if diff(lon_lims) <= 0 || diff(lon_lims) > 2*pi || ...
        diff(lat_lims) <= 0 || any(abs(lat_lims) > pi/2)
    error('sample_sphere_morphology:InvalidDomain', ...
        'Use increasing longitude bounds spanning at most 2*pi and increasing latitude bounds in [-pi/2, pi/2].');
end

if isempty(F)
    lonEdges = linspace(lon_lims(1), lon_lims(2), nlon+1);
    latEdges = linspace(lat_lims(1), lat_lims(2), nlat+1);
else
    if ~isa(F, 'griddedInterpolant') || ~isscalar(F) || numel(F.GridVectors) ~= 2
        error('sample_sphere_morphology:InvalidMap', ...
            'Use a scalar-valued griddedInterpolant on a latitude-longitude grid.');
    end
    gridIAU = F.GridVectors;
    if ~isequal(size(F.Values), [numel(gridIAU{1}), numel(gridIAU{2})]) || ...
            ~isreal(F.Values)
        error('sample_sphere_morphology:InvalidMap', ...
            'Use a real displacement value at each latitude-longitude grid point.');
    end

    latIAU = gridIAU{1};
    lonIAU = gridIAU{2};
    
    nProbe = [1024 512];
    lonCSFEdges = linspace(lon_lims(1), lon_lims(2), nProbe(1)+1);
    latCSFEdges = linspace(lat_lims(1), lat_lims(2), nProbe(2)+1);
    lonCSF = (lonCSFEdges(1:end-1) + lonCSFEdges(2:end))/2;
    latCSF = (latCSFEdges(1:end-1) + latCSFEdges(2:end))/2;
    [lonGridCSF, latGridCSF] = meshgrid(lonCSF, latCSF);
    displ = rotateGriddedInterpolation(F, lonGridCSF, latGridCSF, dcm_CSF2IAU);
    [slopeLon, slopeLat] = gradient(displ, lonCSF, latCSF);
    slopeHyp = hypot(slopeLon, slopeLat);

    % Missing DEM samples contribute the baseline density only.
    slopeHyp = double(slopeHyp);
    slopeHyp(~isfinite(slopeHyp)) = 0;
    slopeHyp = imresize(slopeHyp, [32 64]);
    lonCSFEdges = linspace(lon_lims(1), lon_lims(2), size(slopeHyp, 2)+1);
    latCSFEdges = linspace(lat_lims(1), lat_lims(2), size(slopeHyp, 1)+1);
    lonEdges = sampleEdges(lonCSFEdges, max(slopeHyp, [], 1), nlon, densityRatio);
    latEdges = sampleEdges(latCSFEdges, max(slopeHyp, [], 2), nlat, densityRatio);
end

lon1_CSF = lonEdges(1:end-1);
lon2_CSF = lonEdges(2:end);
lat1_CSF = latEdges(1:end-1);
lat2_CSF = latEdges(2:end);

if flag_plot
    fig = figure('Name', 'Morphology sampling density', 'NumberTitle', 'off');
    if isempty(F)
        densityAxes = axes('Parent', fig);
    else
        layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
        plotAngularCells(nexttile(layout), lonIAU, latIAU, ...
            F.Values(1:end, 1:end), 'IAU', 'Native displacement');
        plotAngularCells(nexttile(layout), lonCSF, latCSF, ...
            displ, 'CSF', 'Displacement in sampling window');
        plotAngularCells(nexttile(layout), lonCSF, latCSF, ...
            slopeHyp, 'CSF', 'Displacement slope per radian');
        densityAxes = nexttile(layout);
    end

    lonWidths = diff(lonEdges);
    latWidths = diff(latEdges);
    uniformCellArea = mean(lonWidths)*mean(latWidths);
    density = uniformCellArea ./ (latWidths(:)*lonWidths);
    plotAngularCells(densityAxes, lonEdges, latEdges, ...
        density, 'CSF', 'Sector density relative to uniform');
    clim(densityAxes, [min(0.9, min(density, [], 'all')), ...
                       max(1.1, max(density, [], 'all'))]);
end
end

function edges = sampleEdges(probeEdges, slope, n, densityRatio)
% Integrate the positive angular density and invert at n+1 probabilities.
peakSlope = max(slope);
if peakSlope == 0 || densityRatio == 1
    edges = linspace(probeEdges(1), probeEdges(end), n+1);
    return
end

density = 1 + (densityRatio-1)*(slope(:)/peakSlope);
mass = density .* diff(probeEdges(:));
cdf = [0; cumsum(mass)];
edges = interp1(cdf, probeEdges(:), linspace(0, cdf(end), n+1), 'linear');
end

function plotAngularCells(ax, lonEdges, latEdges, values, frame, titleText)
% pcolor assigns one flat color per cell, using the lower-left vertex.
imagesc(ax, rad2deg(lonEdges), rad2deg(latEdges), values);
axis image
xlabel(ax, [frame, ' longitude (deg)']);
ylabel(ax, [frame, ' latitude (deg)']);
title(ax, titleText);
colorbar(ax);
set(gca(), 'YDir','reverse')
end
