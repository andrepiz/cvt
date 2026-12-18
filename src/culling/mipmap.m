function [ixs_occluded, iter, np_active, counts] = ...
                mipmap(pos_t2p, dir_r2p, Rsph, dem, ...
                    rays_dist_first, rays_dist_max, rays_step_threshold, rays_radius_max, ...
                    nmaxiter, radial_mipmap, flag_allow_jumps, flag_show_iteration, flag_debug)
%MIPMAP Ray-march one bundle with conservative local minimum and maximum DEM radii.
%   FIND_SPHERE_OCCLUSIONS handles worker partitioning for the MATLAB path.
%   The inputs through FLAG_DEBUG match RAYMARCHING. Each certified jump
%   takes one iteration and may change subsequent fine sample positions.
%   COUNTS = [fine queries, jumps, coarse hits, coarse clears, unchecked].
nhl = size(dir_r2p,2);
if nhl == 0
    ixs_occluded = false(1,0);
    iter = 0;
    np_active = 0;
    counts = zeros(1,5);
    return
end
if ~isscalar(rays_dist_max)
    rays_dist_max = reshape(rays_dist_max,1,[]);
end

% Unsupported bounds use the original MATLAB marcher for this block.
if isempty(radial_mipmap)
    [ixs_occluded,iter,np_active] = raymarching(pos_t2p,dir_r2p,Rsph,dem, ...
        rays_dist_first,rays_dist_max,rays_step_threshold,rays_radius_max, ...
        nmaxiter,flag_show_iteration,flag_debug);
    counts = [NaN,0,0,0,np_active];
    return
end

% Initialize the step scale and the escape radius exactly as raymarching.m.
rays_step_frac = 20*rays_step_threshold/rays_dist_first;
rays_step_frac = max(min(rays_step_frac,1),0.01);
rays_radius_max_mipmap = max(rays_radius_max,max(radial_mipmap.radiusMax,[],'all'))+rays_step_threshold;
rays_radius_max = rays_radius_max+rays_step_threshold;
scale = max(rays_radius_max_mipmap,max(abs(radial_mipmap.radiusMin),[],'all'));
guard = 256*eps(scale);

if flag_debug
    figure()
    ax1 = subplot(1,2,1); grid on; title('Ray Span');
    ax2 = subplot(1,2,2); grid on; title('Ray SDF');
end

nhl = size(pos_t2p,2);
ixs_occluded = false(1,nhl);
inds_act = 1:nhl;
rays_dist = rays_dist_first*ones(1,nhl);
iter_retry = ones(1,nhl);
if isscalar(rays_dist_max)
    rays_dist_max = repmat(rays_dist_max,1,nhl);
end
% Cache the angular limits and tile index scales outside the ray loop.
nLat = size(radial_mipmap.radiusMax,1);
nLon = size(radial_mipmap.radiusMax,2);
latStart = radial_mipmap.latEdges(1);
latEnd = radial_mipmap.latEdges(end);
lonStart = radial_mipmap.lonEdges(1);
lonEnd = radial_mipmap.lonEdges(end);
latScale = nLat/(latEnd-latStart);
lonScale = nLon/(lonEnd-lonStart);
fullCoverage = latStart==-pi/2 && latEnd==pi/2 && lonStart==-pi && lonEnd==pi;
fineCount = 0;
jumpCount = 0;
boundHits = 0;
boundClears = 0;

iter = 0;
for iter = 1:nmaxiter
    % Stop if no active rays remain.
    if isempty(inds_act)
        break
    end
    % Evaluate the current sample in the same frame and convention as
    % raymarching.m. A terminal sample can still be a hit.
    pos_t2r = pos_t2p - dir_r2p.*rays_dist;
    Azrays = atan2(pos_t2r(2,:),pos_t2r(1,:));
    pos_XY = hypot(pos_t2r(1,:),pos_t2r(2,:));
    Hrays = hypot(pos_XY,pos_t2r(3,:));
    Elrays = atan2(pos_t2r(3,:),pos_XY);
    ixs_esc = Hrays >= rays_radius_max;
    ixs_inf = rays_dist >= rays_dist_max;
    ixs_terminal = ixs_inf | ixs_esc;
    rays_sdf = [];

    if flag_allow_jumps || mod(iter-1,8)==0
        % Only covered samples can use the local radius bounds.
        covered = isfinite(Elrays) & isfinite(Azrays) & isfinite(Hrays);
        if ~fullCoverage
            covered = covered & Elrays >= latStart & Elrays <= latEnd & Azrays >= lonStart & Azrays <= lonEnd;
        end
        % Include a fine-cell halo when mapping to these uniform bins.
        i = min(nLat,max(1,1+floor((Elrays-latStart)*latScale)));
        j = min(nLon,max(1,1+floor((Azrays-lonStart)*lonScale)));
        i(~covered) = 1;
        j(~covered) = 1;
        tile = i+(j-1)*nLat;
        lower = reshape(radial_mipmap.radiusMin(tile),1,[]);
        upper = reshape(radial_mipmap.radiusMax(tile),1,[])+rays_step_threshold;
        ixs_occl = covered & Hrays <= lower+rays_step_threshold;
        clearHere = covered & Hrays > upper;
        clearEnd = clearHere & ixs_terminal;
        boundHits = boundHits+nnz(ixs_occl);
        jump = false(size(rays_dist));
        rays_dist_next = rays_dist;

        % Try to clear the rest of a ray or jump within a proven-clear tile.
        candidates = find(clearHere & ~ixs_terminal & pos_XY > guard & iter >= iter_retry);
        if ~isempty(candidates)
            remaining = rays_dist_max(candidates)-rays_dist(candidates);
            % Compute angular bounds only for rays eligible for a coarse step.
            pos_t2r_jump = pos_t2r(:,candidates);
            dir_p2r_jump = -dir_r2p(:,candidates);
            pos_XY_jump = pos_XY(candidates);
            Hrays_jump = Hrays(candidates);
            ixLat_jump = i(candidates);
            ixLon_jump = j(candidates);

            % Convexity bounds both norms along a straight ray. Their tangent lines
            % are lower bounds. The horizontal norm also has a linear upper bound
            % from the triangle inequality. This guarantees clearance throughout the
            % jump and gives safe latitude limits without solving cone intersections.
            speedXY = hypot(dir_p2r_jump(1,:),dir_p2r_jump(2,:));
            speed = hypot(speedXY,dir_p2r_jump(3,:));
            speedPad = 256*eps(1)*speed;
            horizontalDot = pos_t2r_jump(1,:).*dir_p2r_jump(1,:)+pos_t2r_jump(2,:).*dir_p2r_jump(2,:);
            radialDot = horizontalDot+pos_t2r_jump(3,:).*dir_p2r_jump(3,:);
            radialSlope = radialDot./Hrays_jump;
            % First limit the jump by radial clearance.
            advance = min(2*(rays_radius_max_mipmap+guard)./max(speed,realmin), ...
                distanceToLimit(Hrays_jump-upper(candidates),radialSlope-speedPad,guard));
            % Positive root for a ray starting inside the enclosing sphere. The
            % rationalized form for outward rays avoids subtracting nearly equal terms.
            distanceSq = ((rays_radius_max_mipmap+guard)-Hrays_jump).*((rays_radius_max_mipmap+guard)+Hrays_jump);
            root = sqrt(radialDot.^2+speed.^2.*distanceSq);
            horizon = (root-radialDot)./speed.^2;
            outward = radialDot>=0 & speed>0;
            horizon(outward) = distanceSq(outward)./(root(outward)+radialDot(outward));
            horizon(speed==0) = inf;
            horizon = horizon+guard./max(speed,realmin);

            % Then limit the jump so the ray remains inside the latitude bounds.
            horizontalSlope = horizontalDot./pos_XY_jump;
            z = pos_t2r_jump(3,:);
            vz = dir_p2r_jump(3,:);
            sinLower = radial_mipmap.latSin(ixLat_jump);
            cosLower = radial_mipmap.latCos(ixLat_jump);
            sinUpper = radial_mipmap.latSin(ixLat_jump+1);
            cosUpper = radial_mipmap.latCos(ixLat_jump+1);
            lowerSlope = horizontalSlope;
            upperSlope = horizontalSlope;
            lowerSlope(sinLower>0) = speedXY(sinLower>0);
            upperSlope(sinUpper<0) = speedXY(sinUpper<0);
            if numel(radial_mipmap.latEdges)>2 || radial_mipmap.latEdges(1)>-pi/2 || radial_mipmap.latEdges(end)<pi/2
                % Choose the horizontal norm bound that underestimates each latitude constraint.
                lowerLat = distanceToLimit(z.*cosLower-pos_XY_jump.*sinLower, ...
                    vz.*cosLower-lowerSlope.*sinLower-speedPad,guard);
                upperLat = distanceToLimit(pos_XY_jump.*sinUpper-z.*cosUpper, ...
                    upperSlope.*sinUpper-vz.*cosUpper-speedPad,guard);
                if radial_mipmap.latEdges(1)==-pi/2
                    lowerLat(ixLat_jump==1) = inf;
                end
                if radial_mipmap.latEdges(end)==pi/2
                    upperLat(ixLat_jump==numel(radial_mipmap.latEdges)-1) = inf;
                end
                advance = min(advance,min(lowerLat,upperLat));
            end
            % Clip the segment against the tile's longitude boundaries.
            wholeLongitude = numel(radial_mipmap.lonEdges)==2 && ...
                radial_mipmap.lonEdges(1)==-pi && radial_mipmap.lonEdges(end)==pi;
            if ~wholeLongitude
                % Longitude tiles no wider than pi are intersections of two half-planes.
                x = pos_t2r_jump(1,:);
                y = pos_t2r_jump(2,:);
                vx = dir_p2r_jump(1,:);
                vy = dir_p2r_jump(2,:);
                s = radial_mipmap.lonSin(ixLon_jump);
                c = radial_mipmap.lonCos(ixLon_jump);
                lowerLon = distanceToLimit(y.*c-x.*s,vy.*c-vx.*s-speedPad,guard);
                s = radial_mipmap.lonSin(ixLon_jump+1);
                c = radial_mipmap.lonCos(ixLon_jump+1);
                upperLon = distanceToLimit(x.*s-y.*c,vx.*s-vy.*c-speedPad,guard);
                advance = min(advance,min(lowerLon,upperLon));
                % A wedge wider than pi cannot be represented by these two half-planes.
                wideTile = radial_mipmap.lonEdges(ixLon_jump+1)-radial_mipmap.lonEdges(ixLon_jump)>pi;
                advance(wideTile) = 0;
            end
            % Past the outward crossing of the global shell, no tile can
            % produce a hit. The bound only needs to cover up to that point.
            reachesEnd = advance >= min(remaining,horizon);
            clearEnd(candidates(reachesEnd)) = true;
            if flag_allow_jumps
                % Require a useful jump to offset the cost of testing its bounds.
                worthJump = advance >= max(rays_dist_first,2*rays_step_frac*(Hrays(candidates)-lower(candidates)));
                take = ~reachesEnd & worthJump;
                selected = candidates(take);
                rays_dist_next(selected) = min(rays_dist(selected)+advance(take),rays_dist_max(selected));
                jump(selected(rays_dist_next(selected)>rays_dist(selected))) = true;
                jumpCount = jumpCount+nnz(jump);
                % Wait before testing another jump on rays that stayed on fine steps.
                iter_retry(candidates(~jump(candidates))) = iter+8;
            end
        end
        % Evaluate the fine DEM where the coarse bounds did not decide.
        fine = ~(ixs_occl | clearEnd | jump);
        if any(fine)
            Rrays = Rsph+dem(Elrays(fine),Azrays(fine));
            rays_sdf = Hrays(fine)-Rrays;
            ixs_occl(fine) = rays_sdf <= rays_step_threshold;
            rays_dist_next(fine) = min(rays_dist(fine)+rays_step_frac*rays_sdf,rays_dist_max(fine));
            fineCount = fineCount+nnz(fine);
        end
        boundClears = boundClears+nnz(clearEnd);
        ixs_act = ~(ixs_occl | ixs_terminal | clearEnd);
    else
        % Between coarse tests, use the same fine step as raymarching.m.
        Rrays = Rsph+dem(Elrays,Azrays);
        rays_sdf = Hrays-Rrays;
        ixs_occl = rays_sdf <= rays_step_threshold;
        rays_dist_next = min(rays_dist+rays_step_frac*rays_sdf,rays_dist_max);
        fineCount = fineCount+numel(inds_act);
        ixs_act = ~(ixs_occl | ixs_terminal);
    end
    % Record hits in the original sector order and compact the active rays.
    ixs_occluded(inds_act(ixs_occl)) = true;
    inds_act = inds_act(ixs_act);
    rays_dist = rays_dist_next(ixs_act);
    if ~all(ixs_act)
        pos_t2p = pos_t2p(:,ixs_act);
        dir_r2p = dir_r2p(:,ixs_act);
        rays_dist_max = rays_dist_max(ixs_act);
        iter_retry = iter_retry(ixs_act);
    end
    if flag_show_iteration && mod(iter,max(1,round(nmaxiter/10))) == 0
        fprintf('%d%%: %d occluded, %d active, %d jumps\n', ...
            round(iter/nmaxiter*100),nnz(ixs_occluded),numel(inds_act),jumpCount);
    end
    if flag_debug && mod(iter,10) == 0
        plot(ax1,sort(rays_dist));
        plot(ax2,sort(rays_sdf));
        drawnow;
    end
end
np_active = numel(inds_act);
counts = [fineCount,jumpCount,boundHits,boundClears,np_active];
end

function distance = distanceToLimit(value,slope,guard)
distance = inf(size(value));
approaching = slope < 0;
distance(approaching) = (value(approaching)-guard)./-slope(approaching);
distance(value <= guard) = 0;
end
