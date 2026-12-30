function txt = physical_tire_scaling(scale)
    % Matching slip scales for Fy and Mz preserves the small-angle trail.
    txt = "";
    for axle = 1:2
        for side = 1:2
            txt = txt+sprintf('ALPHA_SCALE_FY_TIRE(%d,%d) %.17g\nALPHA_SCALE_MZ_TIRE(%d,%d) %.17g\n', axle, ...
                side, 1/scale, axle, side, 1/scale);
        end
    end
end
