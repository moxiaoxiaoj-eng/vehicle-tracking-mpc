function [plan, pred, info, slack, meta] = checked_backup(s, previous, warm, reference, P, M, ey, epsi, ...
    kappa, pressure)
    N = P.Np;
    rate = P.maxRateDegps*pi/180*P.Ts;
    bound = P.maxSteerDeg*pi/180;
    courseError = epsi+atan2(s.vy, s.v);
    geometric = atan(2.910*kappa)-courseError-atan(ey/max(s.v, 1));
    candidates = [warm(:), repmat(previous, N, 1), zeros(N, 1), repmat(geometric, N, 1)];
    w = [P.qY*ones(N, 1); P.qPsi*ones(N, 1); P.qR*ones(N, 1); P.qBeta*ones(N, 1)];
    w([N, 2*N, 3*N, 4*N]) = w([N, 2*N, 3*N, 4*N])*P.terminalFactor;
    target = [reference(:, 1); reference(:, 2); reference(:, 3); zeros(N, 1)];
    if s.coldLinear
        rlim = zeros(N, 1);
    else
        fric = s.mu*9.80665;
        ab = 2*M.torqueGain*pressure/.325/1501;
        rlim = P.yawCapacityFraction*sqrt(max(fric^2-ab.^2, (.25*fric)^2))/max(s.v, 1);
    end
    bestValid = false;
    bestViolation = Inf;
    bestCost = Inf;
    for j = 1:size(candidates, 2)
        u = candidates(:, j);
        last = previous;
        for k = 1:N
            u(k) = max(last-rate, min(last+rate, max(-bound, min(bound, u(k)))));
            last = u(k);
        end
        U = [repelem(u, 20), repelem(pressure, 20), repmat(s.throttle, 20*N, 1)];
        [Y, ii] = mpc_predict_aligning(s, U, M);
        % Sample the 1 ms rollout at the end of each 20 ms interval.
        Z = Y(20:20:20*N, [3, 4, 1, 2, 5]);
        sr = 0;
        if P.yawConstraint
            sr = max([0; abs(Z(:, 4))-rlim]);
        end
        sb = max([0; abs(Z(:, 3)./max(Z(:, 5), 1))-P.maxBetaDeg*pi/180]);
        feature = [Z(:, 1); Z(:, 2); Z(:, 4); Z(:, 3)./max(Z(:, 5), 1)];
        change = diff([previous; u]);
        cost = sum(w.*(feature-target).^2)+P.rAngle*sum(u.^2)+P.rDelta*sum(change.^2)+P.slackR*sr^2+P.slackBeta*sb^2;
        valid = ii.domainOK && sr <= .3+1e-10 && sb <= .1+1e-10 && isfinite(cost);
        % A feasible clipped plan takes priority over the alternatives.
        if j == 1 && valid
            plan = u;
            pred = Z;
            info = ii;
            slack = [sr; sb];
            meta = struct('kind', 1, 'valid', true, 'violation', 0, 'nonlinearCost', cost, 'hardRateMax', ...
                max(abs(change)), 'hardAngleMax', max(abs(plan)));
            return;
        end
        violation = max(0, ii.maxAlpha/(P.maxAlphaDeg*pi/180)-1)^2+max(0, ii.maxKappa/.2-1)^2+max(0, ...
            sr/.3-1)^2+max(0, sb/.1-1)^2;
        if ~ii.finite
            violation = Inf;
            cost = Inf;
        end
        % If none passes, rank by violation, then cost.
        choose = j == 1 || (valid && ~bestValid) || (valid && bestValid && cost < bestCost) || (~valid && ...
            ~bestValid && (violation < bestViolation || (violation == bestViolation && cost < bestCost)));
        if choose
            plan = u;
            pred = Z;
            info = ii;
            slack = [sr; sb];
            bestValid = valid;
            bestViolation = violation;
            bestCost = cost;
            selected = j;
        end
    end
    meta = struct('kind', selected, 'valid', bestValid, 'violation', bestViolation, 'nonlinearCost', ...
        bestCost, 'hardRateMax', max(abs(diff([previous; plan]))), 'hardAngleMax', max(abs(plan)));
end
