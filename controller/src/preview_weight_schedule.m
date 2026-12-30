function [P, next, meta] = preview_weight_schedule(P, v, kappa, mu, previous, x, first)
    f = P.previewWeight;
    raw = [1; 1];
    next = raw;
    if f.enabled
        units = [f.trackingScale; f.incrementScale];
        if first
            previous = [P.qY; P.rDelta]./units;
        end
        [raw, x.rule] = axle_rule(f, x, v, kappa, mu);
        lo = [f.qYScaleBounds(1); f.rDeltaScaleBounds(1)];
        hi = [f.qYScaleBounds(2); f.rDeltaScaleBounds(2)];
        raw = max(lo, min(hi, raw));
        gain = 1-exp(-P.Ts/f.filterTimeS);
        change = gain*(raw-previous);
        % The rate limit applies to the multipliers.
        limit = f.maxScaleRatePerS*P.Ts;
        next = max(lo, min(hi, previous+max(-limit, min(limit, change))));
        if first
            next = previous;
        end
        P.qY = units(1)*next(1);
        P.rDelta = units(2)*next(2);
    end

    meta = struct('jointInput', x, 'enabled', f.enabled, 'firstWeightHeld', first && f.enabled, ...
        'speedMps', v, 'muUsed', mu, 'previewCurvatureMax', max(abs(kappa(:))), ...
        'previousScale', previous, 'rawScale', raw, 'appliedScale', next, ...
        'effectiveQY', P.qY, 'effectiveRDelta', P.rDelta);
end
