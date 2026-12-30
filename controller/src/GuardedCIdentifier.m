classdef GuardedCIdentifier < handle
    properties
        startupDone = false;
        feedbackMinimum = [];
        cfg;
        geo;
        C;
        stepIndex = 0;
        oldSensor = [];
        alphaState = [0; 0];
        buffer = [];
        blocks = [];
        partial = [];
        lastR = 0;
        eventLog = struct([]);
        lastOutput;
        maxTime = 0;
        lastY = [];
        muReady = false;
        epoch = 0;
        validPartial = true;
        lastForce = [0; 0];
        lastLoad = [1; 1];
        lastAlpha = [0; 0];
    end

    methods
        function o = GuardedCIdentifier(c, g)
            o.cfg = c;
            o.geo = g;
            o.C = c.initialC(:);
            o.lastOutput = [o.C; 0; 0; 0; 0; 0; 0];
        end

        function out = step(o, t, y, u, allowed, epoch)
            timer = tic;
            o.muReady = o.muReady || u(3) > 0;
            o.stepIndex = o.stepIndex+1;
            dt = .001;
            g = 9.80665;
            m = 1501;
            lf = 1.049562958;
            L = 2.910;
            lr = L-lf;
            Iz = 2192.089539;
            h = .5069120586;
            y = y(:);
            v = max(y(1)/3.6, 1);
            vy = y(2)/3.6;
            r = y(3)*pi/180;
            ay = y(4)*g;
            p = y(6)*pi/180;
            X = [y(5)*pi/180, ay, p, 1];
            rear = X*o.geo.rear(:);
            front = (y(7)+y(8))*pi/360;
            alpha = [front-atan2(vy+lf*r+h*p, v); rear-atan2(vy-lr*r+h*p, v)];
            o.lastAlpha = alpha;
            if epoch ~= o.epoch
                o.blocks = [];
                o.validPartial = false;
                o.epoch = epoch;
            end
            o.validPartial = o.validPartial && allowed;
            o.lastOutput(3) = 0;
            o.buffer = [o.buffer, y];
            if size(o.buffer, 2) > 11
                o.buffer = o.buffer(:, end-10:end);
            end
            if size(o.buffer, 2) > 1
                der = (y-o.buffer(:, 1))/((size(o.buffer, 2)-1)*dt);
            else
                der = zeros(size(y));
            end
            fzTotal = m*g*(1+y(10));
            fzr = (fzTotal*lf+m*h*y(9)*g+2044.3154*der(11)*pi/180+1.6*sum(der(12:15))*pi/30)/(2*L);
            fz = [(fzTotal-2*fzr)/2; fzr];
            Fref = [m*g*lr/(2*L); m*g*lf/(2*L)];
            e = exp(-v*dt./o.cfg.responseLength(:));
            o.alphaState = e.*o.alphaState+(1-e).*alpha;
            mu = u(1);
            basis = (fz./Fref).*o.alphaState;
            if isfinite(mu)
                assert(mu >= .2);
                basis = basis./(1+o.cfg.curvature(:).*((o.C./o.cfg.initialC(:)).*o.alphaState/mu).^2);
            end
            camber = 2*fz.*(o.geo.camber*X').*o.geo.camber_Knormalized(:);
            tr = o.cfg.trail;
            o.lastForce = basis.*o.C+camber;
            o.lastLoad = fz;
            row = [basis', camber', m*ay, r, alpha', u(3)];
            o.partial = [o.partial; row];
            if mod(o.stepIndex, 20) == 0
                av = mean(o.partial, 1);
                dr = (r-o.lastR)/.02;
                o.lastR = r;
                o.partial = [];
                % Expire old data even if this 20 ms block is rejected.
                if ~isempty(o.blocks)
                    o.blocks = o.blocks(o.blocks(:, 1) > t-o.cfg.window_s+1e-8, :);
                end
                if o.validPartial
                    o.blocks = [o.blocks; t, av(1:4), av(5), Iz*dr, av(7:8), av(9)];
                    maxBlocks = round(o.cfg.window_s/.02);
                    if size(o.blocks, 1) > maxBlocks
                        o.blocks = o.blocks(end-maxBlocks+1:end, :);
                    end
                    minimum = o.cfg.min_blocks;
                    if ~isempty(o.feedbackMinimum)
                        minimum = o.feedbackMinimum;
                    end
                    reached = ~isempty(o.feedbackMinimum) && size(o.blocks, 1) == minimum;
                    startup = ~o.startupDone && ~isfinite(mu);
                    if startup || reached || mod(size(o.blocks, 1), 10) == 0 || mod(o.stepIndex, 200) == 0
                        B = o.blocks;
                        if startup
                            B = B(B(:, 1) > t-o.cfg.startupWindow_s+1e-8, :);
                        end
                        n = size(B, 1);
                        accepted = false;
                        condA = inf;
                        res = inf;
                        A = [B(:, 2:3); ((lf-tr)*B(:, 2)), ((-lr-tr)*B(:, 3))]/1;
                        Y = [B(:, 6)-sum(B(:, 4:5), 2); (B(:, 7)-(lf-tr)*B(:, 4)+(lr+tr)*B(:, 5))];
                        A(n+1:end, :) = A(n+1:end, :)/L;
                        Y(n+1:end) = Y(n+1:end)/L;
                        if n >= minimum && all(sqrt(mean(B(:, 8:9).^2, 1)) >= o.cfg.min_slip_rms_deg*pi/180)
                            condA = cond(A);
                            candidate = A\Y;
                            lo = o.cfg.C_bounds(:, 1);
                            hi = o.cfg.C_bounds(:, 2);
                            if any(candidate < lo | candidate > hi)
                                opt = optimoptions('lsqlin', 'Display', 'off');
                                candidate = lsqlin(A, Y, [], [], [], [], lo, hi, [], opt);
                            end
                            res = sqrt(mean((A*candidate-Y).^2))/max(200, max(abs(Y)));
                            accepted = condA <= o.cfg.max_condition && res <= o.cfg.max_residual_fraction;
                            if accepted
                                o.C = candidate;
                                o.startupDone = true;
                            end
                            ev = struct('time', t, 'accepted', accepted, 'C', o.C', 'candidate', ...
                                candidate', 'condition', condA, 'relativeResidual', res, 'blocks', n, 'mu', ...
                                mu, 'blockEndTimes', B(:, 1)');
                            if isempty(o.eventLog)
                                o.eventLog = ev;
                            else
                                o.eventLog(end+1) = ev;
                            end
                        end
                        o.lastOutput = [o.C; double(accepted); condA; res; alpha];
                        o.lastOutput(end+1) = double(o.muReady);
                    end
                end
                o.validPartial = true;
            end
            out = o.lastOutput;
            o.maxTime = max(o.maxTime, toc(timer));
            o.lastY = y;
        end
    end
end
