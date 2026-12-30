classdef BasicMPC < handle
    properties
        gripObserver = [];
        startupGrip = [];
        weightState = [1; 1];
        scheduleScale = [1; 1];
        integralY = 0;
        c;
        P;
        M;
        B;
        D;
        history = [];
        last = -inf;
        lastControl = -inf;
        angle = 0;
        warm;
        origin = [];
        path = [];
        eventLog = {};
        maxTime = 0;
        output = zeros(22, 1);
    end

    methods
        function o = BasicMPC(c, P, M)
            o.c = c;
            o.P = P;
            o.M = M;
            if P.aligningShape
                priorPath = fullfile(fileparts(mfilename('fullpath')), '..', 'protocol', ...
                    'aligning_shape_prior.json');
                o.M.aligningPrior = jsondecode(fileread(priorPath));
            end
            o.M.maxAlphaDeg = P.maxAlphaDeg;
            o.M.kinematicMode = P.kinematicMode;
            o.warm = zeros(P.Np, 1);
            o.B = interp1(P.nodes(:), eye(numel(P.nodes)), (1:P.Np)', 'linear');
            o.D = eye(P.Np)-diag(ones(P.Np-1, 1), -1);
            o.output(1) = -1;
            o.path = readmatrix(c.referenceFile);
            assert(size(o.path, 2) == 5 && all(isfinite(o.path), 'all'));
        end

        function out = step(o, t, z, J)
            global COMMANDS
            if t <= o.last
                out = o.output;
                return;
            end
            o.last = t;
            y = z(1:18);
            pose = [z(41), z(42), z(43)*pi/180];
            o.history = [o.history; y'];
            if size(o.history, 1) > 11
                o.history = o.history(end-10:end, :);
            end
            if t < o.c.controlStart || mod(round(t/.001), round(o.P.Ts/.001)) ~= 0
                out = o.output;
                return;
            end
            if isempty(o.origin)
                o.origin = [pose(1)+o.c.initialOffset*sin(pose(3)), pose(2)-o.c.initialOffset*cos(pose(3)), ...
                    pose(3)];
            end

            tm = tic;
            P = o.P;
            N = P.Np;
            n = size(o.B, 2);
            v = y(1)/3.6;
            [sproj, ey, epsi, k0] = o.project(pose);
            sf = sproj+v*P.Ts*(1:N)';
            rr = interp1(o.path(:, 1), o.path(:, 2:5), sf, 'linear', 'extrap');
            ang = o.origin(3);
            gx = o.origin(1)+rr(:, 1)*cos(ang)-rr(:, 2)*sin(ang);
            gy = o.origin(2)+rr(:, 1)*sin(ang)+rr(:, 2)*cos(ang);
            refY = -(gx-pose(1))*sin(pose(3))+(gy-pose(2))*cos(pose(3));
            refPsi = atan2(sin(rr(:, 3)+ang-pose(3)), cos(rr(:, 3)+ang-pose(3)));
            refR = v*rr(:, 4);
            target = [refY; refPsi; refR; zeros(N, 1)];

            integralBefore = o.integralY;
            integralForCost = integralBefore;
            if P.qIntegral > 0 && isfinite(o.lastControl)
                integralForCost = max(-P.integralLimit, min(P.integralLimit, integralBefore+P.Ts*ey));
            end

            knownThrottle = COMMANDS.output(3);
            s = joint_prediction_state(o.history, J, knownThrottle, o.M);
            [s, learned] = online_parameter_selection(s, J, P, o.c.method);
            if strcmp(o.c.method, 'ADAPTIVE')
                s = update_lateral_mu(o, s, J, P, t);
            end
            s.coldLinear = false;
            if ~s.muLearnedUsed
                s.mu = P.initialMu;
            end
            s = mpc_parameter_adoption(s, P);

            weightCurvature = rr(:, 4);
            if P.previewWeight.enabled
                % Curvature preview has its own horizon.
                previewStations = sproj+v*P.Ts*(1:P.previewWeight.calibration.look)';
                weightCurvature = interp1(o.path(:, 1), o.path(:, 5), previewStations, 'linear', 'extrap');
            end

            press = interp1(o.c.plannedBrakeTime, o.c.plannedBrakePressure, t+(0:N-1)'*P.Ts, 'linear', 0);
            u0 = interp1((1:N)', o.warm, P.nodes(:), 'linear');
            uPrev = o.angle;

            sqpCount = P.sqpIterations;
            sqpHistory = {};
            qpClock = zeros(1, sqpCount);
            qpMethod = cell(1, sqpCount);

            for sqpIndex = 1:sqpCount
                % Nominal plan in column 1, perturbation of node j in column j+1.
                plans = o.B*[u0, u0+P.finiteDifference*eye(n)];
                [Zall, iall, Qalpha] = mpc_rollout(s, plans, press, o.M);
                Z0 = Zall(:, :, 1);
                info0 = iall(1);
                f0 = o.features(Z0);
                JJ = zeros(4*N, n);
                for j = 1:n
                    JJ(:, j) = (o.features(Zall(:, :, j+1))-f0)/P.finiteDifference;
                end

                % All SQP iterations in this step use the same weights.
                if sqpIndex == 1
                    x = weight_inputs(s, P, f0, target, JJ, u0, o.B, uPrev, o.M);
                    holdFirst = ~isfinite(o.lastControl);
                    [P, o.scheduleScale, weightMeta] = preview_weight_schedule( ...
                        P, v, weightCurvature, s.predictionMu, o.scheduleScale, x, holdFirst);
                    o.weightState = [P.qY/o.P.qY; P.rDelta/o.P.rDelta];
                end

                alphaEnabled = P.alphaConstraint;
                alphaBase = reshape(Qalpha(:, :, 1), 4*N, 1);
                alphaJ = zeros(4*N, n);
                if alphaEnabled
                    for j = 1:n
                        alphaJ(:, j) = (reshape(Qalpha(:, :, j+1), 4*N, 1)-alphaBase)/P.finiteDifference;
                    end
                end
                w = [P.qY*ones(N, 1); P.qPsi*ones(N, 1); P.qR*ones(N, 1); P.qBeta*ones(N, 1)];
                w([N, 2*N, 3*N, 4*N]) = w([N, 2*N, 3*N, 4*N])*P.terminalFactor;

                cost0 = f0-target-JJ*u0;
                DB = o.D*o.B;
                prev = zeros(N, 1);
                prev(1) = uPrev;
                H = 2*(JJ'*(w.*JJ)+P.rAngle*(o.B'*o.B)+P.rDelta*(DB'*DB));
                f = 2*(JJ'*(w.*cost0)-P.rDelta*DB'*prev);
                if P.qIntegral > 0
                    JI = P.Ts*cumsum(JJ(1:N, :), 1);
                    cI = integralForCost+P.Ts*cumsum(cost0(1:N));
                    H = H+2*P.qIntegral*(JI'*JI);
                    f = f+2*P.qIntegral*JI'*cI;
                end
                H = blkdiag(H, 2*P.slackR, 2*P.slackBeta);
                f = [f; 0; 0];
                H = (H+H')/2+eye(n+2)*1e-9;

                rate = P.maxRateDegps*pi/180*P.Ts;
                A = [DB, zeros(N, 2); -DB, zeros(N, 2)];
                b = [rate+prev; rate-prev];
                if s.coldLinear
                    rlim = zeros(N, 1);
                else
                    fric = s.mu*9.80665;
                    ab = 2*o.M.torqueGain*press/.325/1501;
                    rlim = P.yawCapacityFraction*sqrt(max(fric^2-ab.^2, (.25*fric)^2))/max(v, 1);
                end
                JR = JJ(2*N+1:3*N, :);
                cr = f0(2*N+1:3*N)-JR*u0;
                JB = JJ(3*N+1:4*N, :);
                cb = f0(3*N+1:4*N)-JB*u0;
                if P.yawConstraint
                    A = [A; JR, -ones(N, 1), zeros(N, 1); -JR, -ones(N, 1), zeros(N, 1)];
                    b = [b; rlim-cr; rlim+cr];
                end
                A = [A; JB, zeros(N, 1), -ones(N, 1); -JB, zeros(N, 1), -ones(N, 1)];
                b = [b; P.maxBetaDeg*pi/180-cb; P.maxBetaDeg*pi/180+cb];
                if alphaEnabled
                    alphaConstant = alphaBase-alphaJ*u0;
                    A = [A; alphaJ, zeros(4*N, 2)];
                    b = [b; P.maxAlphaDeg*pi/180-alphaConstant];
                end

                bound = P.maxSteerDeg*pi/180;
                lb = [-bound*ones(n, 1); 0; 0];
                ub = [bound*ones(n, 1); .3; .1];
                fallback = false;
                primal = inf;
                timerQP = tic;
                [solution, status, qpCheck] = solve_mpc_qp_checked(H, f, A, b, lb, ub, [u0; 0; 0]);
                qpClock(sqpIndex) = toc(timerQP);
                qpMethod{sqpIndex} = qpCheck.method;
                if qpCheck.accepted
                    primal = max([0; A*solution-b; lb-solution; solution-ub]);
                    u = solution(1:n);
                    delta = o.B*u;
                    [pred, infop] = o.predict(s, delta, press);
                    gamma = 1;
                    while ~infop.domainOK && gamma > 1/64
                        gamma = gamma/2;
                        delta = o.B*(u0+gamma*(u-u0));
                        [pred, infop] = o.predict(s, delta, press);
                    end
                    if ~infop.domainOK
                        fallback = true;
                        delta = o.B*u0;
                        [pred, infop] = o.predict(s, delta, press);
                    end
                else
                    fallback = true;
                    delta = repmat(uPrev, N, 1);
                    [pred, infop] = o.predict(s, delta, press);
                    gamma = 0;
                end

                meritBase = o.plan_merit(Z0, o.B*u0, target, integralForCost, rlim, uPrev, w, P);
                if ~info0.domainOK
                    meritBase = 1e100;
                end
                meritTrial = o.plan_merit(pred, delta, target, integralForCost, rlim, uPrev, w, P);
                if sqpCount > 1 && ~fallback
                    while meritTrial > meritBase+1e-12 && gamma > 1/64
                        gamma = gamma/2;
                        delta = o.B*(u0+gamma*(u-u0));
                        [pred, infop] = o.predict(s, delta, press);
                        meritTrial = o.plan_merit(pred, delta, target, integralForCost, rlim, uPrev, w, P);
                    end
                    if meritTrial > meritBase+1e-12 && info0.domainOK
                        delta = o.B*u0;
                        pred = Z0;
                        infop = info0;
                        gamma = 0;
                        meritTrial = meritBase;
                    end
                end
                sqpHistory{end+1} = struct('iteration', sqpIndex, 'qpAccepted', qpCheck.accepted, 'gamma', ...
                    gamma, 'baseMerit', meritBase, 'trialMerit', meritTrial, 'domainOK', infop.domainOK);
                if fallback || sqpIndex == sqpCount || max(abs(delta-o.B*u0)) < 1e-7
                    break;
                end
                u0 = interp1((1:N)', delta, P.nodes(:), 'linear');
            end

            if ~all(isfinite(delta))
                delta = zeros(N, 1);
                fallback = true;
            end
            rawDelta = delta;
            last = uPrev;
            for jj = 1:N
                delta(jj) = max(last-rate, min(last+rate, max(-bound, min(bound, delta(jj)))));
                last = delta(jj);
            end
            planProjected = max(abs(rawDelta-delta)) > 1e-10;
            if ~isequal(rawDelta, delta)
                [pred, infop] = o.predict(s, delta, press);
            end

            nonlinearSlackR = 0;
            if P.yawConstraint
                nonlinearSlackR = max([0; abs(pred(:, 4))-rlim]);
            end
            nonlinearSlackB = max([0; abs(pred(:, 3)./max(pred(:, 5), 1))-P.maxBetaDeg*pi/180]);
            slack = [nonlinearSlackR; nonlinearSlackB];
            planAccepted = infop.domainOK && nonlinearSlackR <= .3+1e-10 && nonlinearSlackB <= .1+1e-10;
            fallback = fallback || ~planAccepted;
            backupMeta = struct('kind', 0, 'valid', planAccepted);
            if fallback
                [delta, pred, infop, slack, backupMeta] = checked_backup(s, uPrev, delta, [refY, refPsi, ...
                    refR], P, o.M, ey, epsi, k0, press);
                planAccepted = backupMeta.valid;
            end

            if P.qIntegral > 0 && ~fallback && planAccepted && abs(delta(1)) < bound-1e-7 && ...
                abs(delta(1)-uPrev) < rate-1e-7
                o.integralY = integralForCost;
            end

            o.angle = max(uPrev-rate, min(uPrev+rate, max(-bound, min(bound, delta(1)))));
            o.warm = [delta(2:end); delta(end)];
            elapsed = toc(tm);
            o.maxTime = max(o.maxTime, elapsed);
            o.lastControl = t;
            o.output = [t; o.angle; ey; epsi; sproj; k0; status; primal; slack; double(fallback); ...
                double(learned); s.mu; s.C(:); infop.maxAlpha; infop.maxKappa; max(abs(pred(:, 4))); ...
                atan2(y(2), y(1)); elapsed; double(J.muReady); double(J.cReady && J.cEpoch == J.epoch)];

            ev = struct('qpSeconds', qpClock(1:sqpIndex), 'qpMethods', {qpMethod(1:sqpIndex)}, ...
                'startupMode', s.coldLinear, 'weightSchedule', weightMeta, 'aligningShape', ...
                P.aligningShape, 'sqpIterations', numel(sqpHistory), 'sqpHistory', {sqpHistory}, 'time', t, ...
                'headingMode', P.headingMode, 'kinematicMode', P.kinematicMode, 'integralBefore', ...
                integralBefore, 'integralForCost', integralForCost, 'integralAfter', o.integralY, 'state', ...
                s, 'reference', [refY, refPsi, refR], 'project', [sproj, ey, epsi, k0], 'previous', uPrev, ...
                'nodes0', u0, 'nodesSolution', solution, 'deltaPlan', delta, 'pressure', press, ...
                'prediction', pred, 'info', infop, 'output', o.output', 'gamma', gamma, 'qpCheck', ...
                rmfield(qpCheck, 'lambdaOriginal'), 'planAccepted', planAccepted, 'planProjected', ...
                planProjected, 'alphaConstraint', alphaEnabled, 'yawConstraint', P.yawConstraint, ...
                'yawLimit', rlim, 'backup', backupMeta);
            if mod(numel(o.eventLog), 25) == 0
                ev.audit = struct('H', H, 'f', f, 'A', A, 'b', b, 'lb', lb, 'ub', ub, 'Jacobian', JJ, ...
                    'baseFeatures', f0, 'featureTarget', target, 'lambdaOriginal', qpCheck.lambdaOriginal);
                if alphaEnabled
                    ev.audit.alphaJacobian = alphaJ;
                    ev.audit.alphaBase = alphaBase;
                end
            else
                ev.audit = [];
            end
            o.eventLog{end+1} = ev;
            out = o.output;
        end

        function J = plan_merit(o, Z, delta, target, I, rlim, previous, w, P)
            N = P.Np;
            error = o.features(Z)-target;
            change = diff([previous; delta]);
            sr = 0;
            if P.yawConstraint
                sr = max([0; abs(Z(:, 4))-rlim]);
            end
            sb = max([0; abs(Z(:, 3)./max(Z(:, 5), 1))-P.maxBetaDeg*pi/180]);
            J = sum(w.*error.^2)+P.rAngle*sum(delta.^2)+P.rDelta*sum(change.^2)+P.slackR*sr^2+P.slackBeta*sb^2;
            if P.qIntegral > 0
                J = J+P.qIntegral*sum((I+P.Ts*cumsum(error(1:N))).^2);
            end
        end

        function [Z, info] = predict(o, s, delta, press)
            [Z, info] = mpc_rollout(s, delta(:), press(:), o.M);
        end

        function f = features(o, Z)
            heading = Z(:, 2);
            if strcmp(o.P.headingMode, 'velocity')
                heading = atan2(sin(heading+atan2(Z(:, 3), max(Z(:, 5), 1))), cos(heading+atan2(Z(:, 3), ...
                    max(Z(:, 5), 1))));
            end
            f = [Z(:, 1); heading; Z(:, 4); Z(:, 3)./max(Z(:, 5), 1)];
        end

        function [sp, ey, ep, k] = project(o, pose)
            a = o.origin(3);
            dx = pose(1)-o.origin(1);
            dy = pose(2)-o.origin(2);
            px = cos(a)*dx+sin(a)*dy;
            py = -sin(a)*dx+cos(a)*dy;
            [~, i] = min((o.path(:, 2)-px).^2+(o.path(:, 3)-py).^2);
            q = o.path(i, :);
            ds = (px-q(2))*cos(q(4))+(py-q(3))*sin(q(4));
            sp = q(1)+ds;
            ref = interp1(o.path(:, 1), o.path(:, 2:5), sp, 'linear', 'extrap');
            ey = -(px-ref(1))*sin(ref(3))+(py-ref(2))*cos(ref(3));
            ep = atan2(sin(pose(3)-a-ref(3)), cos(pose(3)-a-ref(3)));
            k = ref(4);
        end
    end
end
