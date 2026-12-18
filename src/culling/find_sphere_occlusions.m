function [ixs_occluded, Hrays, Rrays] = find_sphere_occlusions(Rsph, pos_t2p, dir_r2p, dem, ...
                                            nrs, rays_dist_max, nworkers, algorithm_intersection, method_sampling, ...
                                            rays_step_threshold, rays_dist_first, rays_radius_max, flag_print_rays_stats, ...
                                            radial_mipmap)
%FIND_SPHERE_OCCLUSIONS Find the indexes of the occluded points in a sphere
%of given radius Rsph, considering the point coordinates wrt sphere center pos_t2p, 
%the directions of the ray at each point dir_r2p and a Digital-Elevation-Map 
%in GriddedInterpolant format dem.
%The occlusions are found by sampling nrs rays from the point along the
%direction specified at each sector and computing the height from the surface
%along the radial direction. If at least a point along the ray has a negative
%height, the sector from where the ray originated is occluded.
%The rays are propagated up to a maximum span distance rays_dist_max.
%The rays are propagated until their distance from the sphere center is under rays_radius_max.
% Use 'iterative' with 'raymarching' or 'mipmap'. Each uses its matching MEX
% when available and supported. Pass bounds from BUILD_RADIAL_MIPMAP as the
% last input to reuse them across calls with the same DEM and radius.

if ~isa(dem, 'griddedInterpolant') && ~isa(dem, 'scatteredInterpolant')
    error('Please provide dem as a gridded interpolant')
end

if ~exist('flag_print_rays_stats', 'var')
    flag_print_rays_stats = true;   % Print some statistics of the ray intersection algorithm
end

% Ray settings
if ~exist('rays_dist_first', 'var')
    rays_dist_first = 0.5*Rsph(1)*pi/min(size(dem.Values))/2;   % half the span of a pixel of DEM map
end
if ~exist('rays_step_threshold', 'var')
    rays_step_threshold = rays_dist_first/400;   % 1/400 of the first step
end
if ~exist('rays_radius_max', 'var')
    rays_radius_max = max(Rsph) + max(dem.Values(:));   
end

nhl = size(dir_r2p, 2);
if nhl == 0
    ixs_occluded = false;
    Hrays = [];
    Rrays = [];
    return
end

switch algorithm_intersection

    case 'sampling'

        switch method_sampling
            case 'logspace'
                if numel(rays_dist_first) == 1 && numel(rays_dist_max) == 1
                    rays_dist = logspace(log10(rays_dist_first), log10(rays_dist_max), nrs)';
                else
                    rays_dist = rays_dist_first + (rays_dist_max - rays_dist_first) .* logspace(0, 1, nrs)';
                end
            case 'linspace'
                if numel(rays_dist_first) == 1 && numel(rays_dist_max) == 1
                    rays_dist = linspace(rays_dist_first, rays_dist_max, nrs)';
                else
                    rays_dist = rays_dist_first + (rays_dist_max - rays_dist_first) .* linspace(0, 1, nrs)';
                end
            otherwise
                error('Sampling method not recognized. use logspace or linspace.')
        end
        if nworkers > 1
            % For each ray step, find height and azimuth/elevation coordinates
            Hrays = zeros(nrs, nhl);
            Azrays = zeros(nrs, nhl);
            Elrays = zeros(nrs, nhl);
            parfor (ix = 1:nrs, nworkers)
            %for ix = 1:nrs
                pos_t2r = pos_t2p - dir_r2p.*rays_dist(ix, :);
                sph_t2r = sph_coord_fast(pos_t2r);
                Hrays(ix, :) = sph_t2r(1,:);
                Azrays(ix, :) = sph_t2r(2,:);
                Elrays(ix, :) = sph_t2r(3,:);
            end
            % Interpolate body radius at the location of the rays in IAU frame
            if numel(Rsph) == 1
                Rbody = Rsph;
            else
                Rbody = find_triaxial_radius(Azrays, Elrays, Rsph);
            end
            Rrays = Rbody + dem(Elrays, Azrays);
            rays_step = Hrays - Rrays;
            ixs_occluded = any(rays_step <= rays_step_threshold, 1);
        else
            % Fully vectorized version
            pos_t2r = pos_t2p - dir_r2p.*reshape(rays_dist, 1, size(rays_dist, 2), nrs);
            sph_t2r = sph_coord_fast(pos_t2r);
            Hrays = permute(sph_t2r(1,:,:), [2 3 1]);
            Azrays = permute(sph_t2r(2,:,:), [2 3 1]);
            Elrays = permute(sph_t2r(3,:,:), [2 3 1]);
            if numel(Rsph) == 1
                Rbody = Rsph;
            else
                Rbody = find_triaxial_radius(Azrays, Elrays, Rsph);
            end
            Rrays = Rbody + dem(Elrays, Azrays);
            rays_dist = Hrays - Rrays;
            ixs_occluded = any(rays_dist <= rays_step_threshold, 2)';
        end

    case 'iterative'
        
        Hrays = [];
        Rrays = [];

        switch method_sampling

            case 'raymarching'

                if exist('raymarching_mex','file') == 3
                    mex_options = [rays_dist_first, rays_step_threshold, rays_radius_max, double(nrs), double(nworkers)];
                    dem_grid = dem.GridVectors;
                    dem_values = dem.Values;
                    try
                        [ixs_occluded, ixs_retry, iter, np_active] = raymarching_mex( ...
                            pos_t2p, dir_r2p, rays_dist_max, Rsph, ...
                            double(dem_grid{1}), double(dem_grid{2}), dem_values, mex_options);
                    catch mexError
                        if ~any(strcmp(mexError.identifier,{'MATLAB:mex:ErrInvalidMEXFile','MATLAB:invalidMEXFile'}))
                            rethrow(mexError)
                        end
                        warning('cvt:occlusion:InvalidMex','Could not load raymarching_mex. Using MATLAB. %s',mexError.message);
                    end
                    % Re-run rays near numerical thresholds with MATLAB's interpolant.
                    if any(ixs_retry)
                        rays_dist_max_retry = rays_dist_max;
                        if ~isscalar(rays_dist_max)
                            rays_dist_max_retry = rays_dist_max(ixs_retry);
                        end
                        [ixs_occluded(ixs_retry), iter_retry, np_active_retry] = raymarching( ...
                            pos_t2p(:,ixs_retry), dir_r2p(:,ixs_retry), Rsph, dem, ...
                            rays_dist_first, rays_dist_max_retry, rays_step_threshold, rays_radius_max, ...
                            nrs, false, false);
                        iter = max(iter, iter_retry);
                        np_active = np_active + np_active_retry;
                    end
                    percActiveRays = np_active/nhl;
                    percRaysDone = iter/nrs;
                    if flag_print_rays_stats
                        fprintf('Raymarching MEX, %d rays retried in MATLAB. ',nnz(ixs_retry));
                    end
                elseif nworkers <= 1
                    %---Single-call raymarching
                    [ixs_occluded, iter, np_active] = raymarching(pos_t2p, dir_r2p, Rsph, dem, ...
                                                                rays_dist_first, rays_dist_max, rays_step_threshold, rays_radius_max, ...
                                                                nrs, true, false);
                    percActiveRays = np_active/nhl;
                    percRaysDone = iter/nrs;
                else
                    %---Multiple-call raymarching
                    % Creating pools
                    idx_Pools = ceil(linspace(0, nhl, double(nworkers + uint8(1))));
                    npools = length(idx_Pools) - 1;
                    pos_t2p_pools = cell(1, npools);
                    dir_r2p_pools = cell(1, npools);
                    rays_dist_max_pools = cell(1, npools);
                    for idx = 1:npools
                        idx_temp = idx_Pools(idx) + 1:idx_Pools(idx + 1);
                        pos_t2p_pools{idx} = pos_t2p(:, idx_temp);
                        dir_r2p_pools{idx} = dir_r2p(:, idx_temp);
                        if numel(rays_dist_max) == 1
                            rays_dist_max_pools{idx} = rays_dist_max;
                        else
                            rays_dist_max_pools{idx} = rays_dist_max(:, idx_temp);
                        end
                    end
                    % Parfor call
                    parfor (idx = 1:npools, nworkers)
                    %for idx = 1:npools
                        [ixs_occluded_pool{idx}, iter{idx}, np_active{idx}] = raymarching(pos_t2p_pools{idx}, dir_r2p_pools{idx}, Rsph, dem, ...
                                                                        rays_dist_first, rays_dist_max_pools{idx}, rays_step_threshold, rays_radius_max, ...
                                                                        nrs, false, false);
                    end
                    % Concatenate 
                    ixs_occluded = [ixs_occluded_pool{:}];
                    percActiveRays = sum([np_active{:}])./nhl;
                    percRaysDone = mean([iter{:}])./nrs;
                end
        
                if ~isempty(percActiveRays)
                    if flag_print_rays_stats; fprintf([num2str(round(1e2*percRaysDone)),'%% completed, ',num2str(round(1e2*percActiveRays)),'%% left unchecked.']); end
                    if percActiveRays > 0.1 
                        fprintf('\n')
                        warning('More than 10% of points were left unchecked for occlusions. Increase number of rays in setting.culling.occlusion_rays or increase the shadow accuracy in setting.culling.occlusion_accuracy to improve the rendering of shadows, if needed.')
                    end
                end
        
            case 'mipmap'

                flag_allow_jumps = true;
                if nargin >= 14 && isstruct(radial_mipmap) && isscalar(radial_mipmap) && isfield(radial_mipmap,'F')
                    radial_mipmap = radial_mipmap.F;
                end
                if nargin < 14 || isempty(radial_mipmap)
                    warning('cvt:occlusion:MissingMipmap', ...
                        'No radial mipmap supplied. Building bounds from the DEM.');
                    radial_mipmap = build_radial_mipmap(dem, Rsph);
                end
                
                ixs_occluded = [];
                if exist('mipmap_mex','file') == 3 && ~isempty(radial_mipmap)
                    mex_options = [rays_dist_first, rays_step_threshold, rays_radius_max, double(nrs), double(nworkers)];
                    dem_grid = dem.GridVectors;
                    dem_values = dem.Values;
                    try
                        [ixs_occluded, ixs_retry, counts] = mipmap_mex( ...
                            pos_t2p, dir_r2p, rays_dist_max, Rsph, ...
                            double(dem_grid{1}), double(dem_grid{2}), dem_values, mex_options, ...
                            radial_mipmap, flag_allow_jumps);
                    catch mexError
                        if ~any(strcmp(mexError.identifier,{'MATLAB:mex:ErrInvalidMEXFile','MATLAB:invalidMEXFile'}))
                            rethrow(mexError)
                        end
                        warning('cvt:occlusion:InvalidMex','Could not load mipmap_mex. Using MATLAB. %s',mexError.message);
                    end
                end

                flag_usedMex = ~isempty(ixs_occluded);
                if flag_usedMex
                    % Retry ambiguous native rays in one MATLAB bundle.
                    if any(ixs_retry)
                        rays_dist_max_retry = rays_dist_max;
                        if ~isscalar(rays_dist_max)
                            rays_dist_max_retry = rays_dist_max(ixs_retry);
                        end
                        [ixs_occluded(ixs_retry), ~, ~, counts_retry] = mipmap( ...
                            pos_t2p(:,ixs_retry), dir_r2p(:,ixs_retry), Rsph, dem, ...
                            rays_dist_first, rays_dist_max_retry, rays_step_threshold, rays_radius_max, ...
                            nrs, radial_mipmap, flag_allow_jumps, false, false);
                        counts = counts + counts_retry;
                    end
                elseif nworkers <= 1
                    %---Single-call mipmap
                    [ixs_occluded, ~, ~, counts] = mipmap(pos_t2p, dir_r2p, Rsph, dem, ...
                        rays_dist_first, rays_dist_max, rays_step_threshold, rays_radius_max, ...
                        nrs, radial_mipmap, flag_allow_jumps, false, false);
                else
                    %---Multiple-call mipmap
                    % Partition rays into nonempty contiguous bundles. Scalar
                    % endpoints are shared, per-ray endpoints follow the rays.
                    npools = min(nhl,double(nworkers));
                    idx_Pools = ceil(linspace(0,nhl,npools+1));
                    pos_t2p_pools = cell(1,npools);
                    dir_r2p_pools = cell(1,npools);
                    rays_dist_max_pools = cell(1,npools);
                    for idx = 1:npools
                        idx_temp = (idx_Pools(idx)+1):idx_Pools(idx+1);
                        pos_t2p_pools{idx} = pos_t2p(:,idx_temp);
                        dir_r2p_pools{idx} = dir_r2p(:,idx_temp);
                        if isscalar(rays_dist_max)
                            rays_dist_max_pools{idx} = rays_dist_max;
                        else
                            rays_dist_max_pools{idx} = rays_dist_max(idx_temp);
                        end
                    end

                    % Thread pools require their full size in parfor. If
                    % the requested cap is smaller, run the bundles on the client.
                    nworkers_mipmap = double(nworkers);
                    pool = gcp('nocreate');
                    if isa(pool,'parallel.ThreadPool')
                        if nworkers_mipmap < pool.NumWorkers
                            nworkers_mipmap = 0;
                        else
                            nworkers_mipmap = pool.NumWorkers;
                        end
                    end
                    ixs_occluded_pool = cell(1,npools);
                    counts_pool = zeros(npools,5);
                    parfor (idx = 1:npools, nworkers_mipmap)
                        [ixs_occluded_pool{idx}, ~, ~, counts_pool(idx,:)] = ...
                            mipmap(pos_t2p_pools{idx}, dir_r2p_pools{idx}, Rsph, dem, ...
                                rays_dist_first, rays_dist_max_pools{idx}, rays_step_threshold, rays_radius_max, ...
                                nrs, radial_mipmap, flag_allow_jumps, false, false);
                    end
                    % Restore the original sector order and sum the counters.
                    ixs_occluded = [ixs_occluded_pool{:}];
                    counts = sum(counts_pool,1);
                end

                % Report the work done and rays still active at the limit.
                if flag_print_rays_stats
                    if isempty(radial_mipmap)
                        fprintf('Radial mipmap unavailable. MATLAB raymarching, %d unchecked.',counts(5));
                    else
                        fprintf(['Radial mipmap: %d fine queries, %d coarse advances, ', ...
                            '%d coarse hits, %d coarse clears, %d unchecked.'],counts);
                        if flag_usedMex
                            fprintf(' MEX, %d rays retried in MATLAB.',nnz(ixs_retry));
                        end
                    end
                end
                if counts(5) > 0.1*nhl
                    warning('More than 10%% of rays reached the occlusion iteration limit.');
                end

            otherwise
                error('Sampling method not recognized. Use raymarching or mipmap.')
        end

    otherwise
        error('Intersection method not recognized. Use sampling or iterative.')
end

end