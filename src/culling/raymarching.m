function [ixs_occluded, iter, np_active] = ...
                raymarching(pos_t2p, dir_r2p, Rsph, dem, ...
                    rays_dist_first, rays_dist_max, rays_step_threshold, rays_radius_max, ...
                    nmaxiter, flag_show_iteration, flag_debug)

nhl = size(dir_r2p, 2);
rays_dist     = rays_dist_first * ones(1, nhl);
ixs_occluded  = false(1, nhl);

rays_step_frac = 20*rays_step_threshold/rays_dist_first;
rays_step_frac = max(min(rays_step_frac, 1), 0.01);    % clamp to 1e-2 and 1
rays_radius_max = rays_radius_max + rays_step_threshold;

if flag_debug
    figure()
    ax1 = subplot(1,2,1); grid on, hold on; title('Ray Span'); yline(rays_dist_max);
    ax2 = subplot(1,2,2); grid on, hold on; yline(rays_step_threshold); title('Ray SDF');
end

if numel(Rsph) == 1
    flagIsSphere = true;
else
    flagIsSphere = false;
end
if ~isscalar(rays_dist_max)
    flagRaysDistMaxVec = true;
else
    flagRaysDistMaxVec = false;
end

inds_act = 1:nhl;
for iter = 1:nmaxiter

    % Stop if no active rays remain
    if isempty(inds_act)
        break;
    end

    % Ray-march for each active ray
    pos_t2r = pos_t2p - dir_r2p .* rays_dist;
    
    % Spherical coordinates
    Azrays = atan2(pos_t2r(2,:), pos_t2r(1,:));
    pos_XY = hypot(pos_t2r(1,:), pos_t2r(2,:));
    Hrays = hypot(pos_XY, pos_t2r(3,:));
    Elrays = atan2(pos_t2r(3,:), pos_XY);

    % Interpolate body radius at ray positions
    if flagIsSphere
        Rrays = Rsph + dem(Elrays, Azrays);
    else
        Rrays = find_triaxial_radius(Azrays, Elrays, Rsph) + dem(Elrays, Azrays);
    end
    rays_sdf = Hrays - Rrays;

    % Update status arrays
    ixs_esc = Hrays >= rays_radius_max;
    ixs_inf = rays_dist >= rays_dist_max;
    ixs_occl = rays_sdf <= rays_step_threshold;
    ixs_act = ~(ixs_inf | ixs_occl | ixs_esc);

    % Step ray distance for remaining active rays
    %rays_dist = rays_dist(ixs_act) + rays_step_frac*abs(rays_sdf(ixs_act)); % with abs: intersection may be missed 
    rays_dist = rays_dist(ixs_act) + rays_step_frac*rays_sdf(ixs_act); % without abs: works like an interior point algorithm
    if flagRaysDistMaxVec
        rays_dist_max = rays_dist_max(ixs_act);
    end

    % Clamp distance to max, so that hits are not checked behind the observer
    rays_dist = min(rays_dist, rays_dist_max);

    % Compact rays position and directions
    if ~all(ixs_act)
        pos_t2p = pos_t2p(:, ixs_act);
        dir_r2p = dir_r2p(:, ixs_act);
    end

    % Only process currently active rays using index vector
    ixs_occluded(inds_act(ixs_occl)) = true;
    inds_act(~ixs_act) = [];

    if flag_show_iteration
        if mod(iter, max(1, round(nmaxiter/10))) == 0
        fprintf('%d%%: %d occluded, %d active\n', ...
            round(iter/nmaxiter*100), sum(ixs_occluded), numel(inds_act));
        end
    end

    if flag_debug
        if (mod(iter, 10) == 0)
        plot(ax1, sort(rays_dist)), plot(ax2, sort(rays_sdf))
        drawnow;
        end
    end
end

np_active = numel(inds_act);

end
