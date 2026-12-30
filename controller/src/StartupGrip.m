classdef StartupGrip < handle
    properties
        model;
        fyTable;
        mzTable;
        originC;
        limits;
        cost;
        total;
        count = 0;
        votes = [];
        lastC;
    end

    methods
        function o = StartupGrip(root, P)
            o.model = LateralMuShadow(root, P.initialC, 1, NaN);
            o.model.shape(1:2) = P.observerPeakScale*o.model.shape(1:2);
            f = jsondecode(fileread(fullfile(root, 'protocol', 'startup_fy.json')));
            m = jsondecode(fileread(fullfile(root, 'protocol', 'aligning_shape_prior.json')));
            x = m.alphaBreaks_rad(:);
            z = m.loadBreaks_N(:);
            o.fyTable = griddedInterpolant({x, z}, f.forceValues_N, 'spline', 'nearest');
            o.mzTable = griddedInterpolant({x, z}, m.momentValues_Nm, 'spline', 'nearest');
            o.originC = m.originC_NperRad(:)';
            o.limits = [x(1), x(end), z(1), z(end)];
            o.lastC = P.initialC(:)';
            o.cost = zeros(25, numel(o.model.grid));
            o.total = zeros(1, numel(o.model.grid));
        end

        function [seed, support] = step(o, s, ready, P)
            rule = P.startupFit;
            seed = NaN;
            support = [NaN, NaN];
            ref = P.initialC(:)';
            C = ref;
            if ready && max(abs(s.C(:)'./ref-1)) > P.observerCNominalTolerance
                C = s.C(:)';
            end
            if max(abs(C./o.lastC-1)) >= .03
                o.lastC = C;
                o.cost(:) = 0;
                o.total(:) = 0;
                o.count = 0;
                o.votes = [];
            end
            model = o.model;
            model.C = C;
            model.K = s.K;
            [~, v] = model.forces(s);
            mu = model.grid(:);
            x = (s.alpha(:)'.*(C./o.originC))./mu;
            x = max(o.limits(1), min(o.limits(2), x));
            loads = max(o.limits(3), min(o.limits(4), repmat(v.fz, numel(mu), 1)));
            pure = 2*mu.*o.fyTable(x, loads)+v.camber;
            mz = sum(2*mu.*o.mzTable(x, loads), 2);
            front = pure(:, 1)+s.drive*sin(s.steer);
            rear = pure(:, 2).*v.rearGain+v.driveSide;
            lf = 1.049562958;
            L = 2.910;
            lr = L-lf;
            bodyForce = 1501*s.ay;
            measuredMoment = L*s.frontForce-(lr+model.shape(7))*bodyForce;
            predictedMoment = lf*front-lr*rear-mz+v.wheelMoment+model.joint(6)*(pure(:, 2)-rear);
            % Divide the yaw moment residual by the wheelbase to get an equivalent force.
            loss = (((front+rear-bodyForce)/100).^2+((predictedMoment-measuredMoment)/(L*75)).^2)';
            slot = mod(o.count, 25)+1;
            o.total = o.total-o.cost(slot, :)+loss;
            o.cost(slot, :) = loss;
            o.count = o.count+1;
            [minimum, j] = min(o.total);
            best = mu(j);
            region = mu(o.total <= minimum+3.84);
            support = [region(1), region(end)];
            if ~ready || o.count < 10 || j == 1 || j == numel(mu) || ...
                diff(support) > best*rule.relativeWidth+1e-12 || ...
                abs(s.ay) < rule.loadFraction*9.80665*best || minimum/min(o.count, 25) > 9
                o.votes = [];
                return
            end
            slots = mod(o.count-(1:8), 25)+1;
            [~, k] = min(sum(o.cost(slots, :), 1));
            if abs(mu(k)-best) > rule.shortAgreement+1e-12
                o.votes = [];
                return;
            end
            o.votes = [o.votes, best];
            if numel(o.votes) < 3
                return;
            end
            o.votes = o.votes(end-2:end);
            if max(o.votes)-min(o.votes) <= .02+1e-12
                seed = best;
            end
        end
    end
end
