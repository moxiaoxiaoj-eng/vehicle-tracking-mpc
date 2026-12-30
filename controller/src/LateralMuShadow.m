classdef LateralMuShadow < handle
    properties
        provisional = false;
        earlyCandidates = [];
        slowGain = 1;
        resetC;
        C;
        K;
        mu;
        grid = (.20:.005:1.15);
        cost = zeros(25, 191);
        total = zeros(1, 191);
        count = 0;
        jumpConfig = [];
        armed = false;
        voteCount = 0;
        voteSign = 0;
        alarm = 0;
        qualityGate = [];
        recentAy = zeros(1, 25);
        shape;
        geo;
        joint;
        long;
        tyre;
        rows = zeros(0, 7);
        prior;
    end

    methods
        function o = LateralMuShadow(root, C, K, initialMu)
            o.C = reshape(C, 1, 2);
            o.resetC = o.C;
            o.K = K;
            o.mu = initialMu;
            o.prior = struct('C', o.C, 'K', K, 'initialMu', initialMu, 'frozen', true);
            q = jsondecode(fileread(fullfile(root, 'protocol/lateral_saturation.json')));
            o.shape = q.parameters(:)';
            o.geo = jsondecode(fileread(fullfile(root, 'protocol/geometry_v2.json')));
            q = jsondecode(fileread(fullfile(root, 'protocol/joint_fit_dev.json')));
            o.joint = q.joint(:)';
            q = jsondecode(fileread(fullfile(root, 'protocol/long_joint_fit.json')));
            o.long = q.rear_combined_longitudinal(:)';
            q = jsondecode(fileread(fullfile(root, 'protocol/tyre_model_v2.json')));
            o.tyre = q.parameters(:)';
        end

        function [force, extra] = forces(o, s)
            m = 1501;
            g = 9.80665;
            lf = 1.049562958;
            L = 2.910;
            lr = L-lf;
            h = .5069120586;
            Fref = [m*g*lr/(2*L), m*g*lf/(2*L)];
            mu = o.grid(:);
            a = s.alpha(:)';
            fzr = max(300, (m*g*lf+m*h*s.ax)/(2*L)+s.loadResidual);
            fz = [(m*g-2*fzr)/2, fzr];
            X = [s.phi, s.ay, s.p, 1];
            rear = X*o.geo.rear(:);
            cam = 2*fz.*(X*o.geo.camber').*o.geo.camber_Knormalized(:)';
            D = 2*mu.*fz.*o.shape(1:2);
            B = o.C.*fz./Fref./(o.shape(3:4).*D);
            z = B.*a;
            pure = D.*sin(o.shape(3:4).*atan(z-o.shape(5:6).*(z-atan(z))))+cam;
            vw = s.v+s.vResidual-s.r*[.75, -.75];
            kap = (.325*s.omega(:)'-vw)./max(vw, 1);
            q = o.long;
            wx = cos(q(4)*atan(q(2)*a(2)./mu./sqrt(1+(q(3)*kap./mu).^2)));
            lz = max(300, fzr+[-s.ay, s.ay]*q(1));
            q = o.tyre;
            zz = o.K*q(2)/(q(1)*q(3))*kap./mu;
            fx = mu.*q(1).*lz.*sin(q(3)*atan(zz-q(4)*(zz-atan(zz)))).*wx;
            q = o.joint;
            wy = max(0, cos(q(4)*atan(q(2)*kap./mu./sqrt(1+(q(3)*a(2)./mu).^2))));
            ly = max(300, fzr+[-s.ay, s.ay]*q(1));
            fyr = sum(pure(:, 2)/2.*ly/fzr.*wy, 2)+sum(fx, 2)*sin(rear);
            fyf = pure(:, 1)+s.drive*sin(s.steer);
            force = (fyf+fyr)';
            if nargout > 1
                extra = struct('fz', fz, 'camber', cam, 'rearGain', sum(ly/fzr.*wy, 2)/2, 'driveSide', ...
                    sum(fx, 2)*sin(rear), 'wheelMoment', .75*(fx(:, 2)-fx(:, 1)));
            end
        end

        function step(o, t, s)
            timer = tic;
            f = o.forces(s);
            c = ((f-1501*s.ay)/100).^2;
            slot = mod(o.count, 25)+1;
            o.total = o.total-o.cost(slot, :)+c;
            o.cost(slot, :) = c;
            o.count = o.count+1;
            [value, j] = min(o.total);
            region = o.grid(o.total <= value+3.84);
            width = region(end)-region(1);
            quality = value/min(o.count, 25);
            accepted = o.count >= 10 && j > 1 && j < numel(o.grid) && width <= .1+1e-12 && quality <= 9;
            if ~isempty(o.qualityGate)
                ay = abs(s.ay);
                o.recentAy(slot) = ay;
                peak = max(o.recentAy(1:min(o.count, size(o.cost, 1))));
                sufficientLoad = ay >= o.qualityGate.min_ay_over_candidate_mu_g*9.80665*o.grid(j);
                nearRecentPeak = ay >= o.qualityGate.min_fraction_of_recent_peak_ay*peak;
                accepted = accepted && sufficientLoad && nearRecentPeak;
            end
            o.alarm = 0;
            if ~isempty(o.jumpConfig)
                [o.alarm, fastMu] = jump_update(o, s);
            end
            if o.alarm ~= 0
                o.mu = fastMu;
                accepted = true;
            elseif accepted
                if o.armed
                    o.mu = o.mu+o.slowGain*(o.grid(j)-o.mu);
                else
                    o.mu = o.grid(j);
                end
                o.armed = true;
            end
            o.rows(end+1, :) = [t, o.mu, o.grid(j), accepted, width, quality, toc(timer)];
        end
    end
end
