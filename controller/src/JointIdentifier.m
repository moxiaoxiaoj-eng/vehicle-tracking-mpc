classdef JointIdentifier < handle
    properties
        muCore;
        cCore;
        q;
        mu = NaN;
        K = 1;
        muReady = false;
        cReady = false;
        epoch = 0;
        cEpoch = 0;
        pulseValid = true;
        lastMuTime = NaN;
        lastCTime = NaN;
        eventLog = {};
        lastCEvents = 0;
        lastMuEvents = 0;
        maxTime = 0;
        lastOutput = zeros(22, 1);
    end

    methods
        function o = JointIdentifier(M, C, G, Q)
            o.muCore = LongMuEstimator(M);
            o.cCore = GuardedCIdentifier(C, G);
            o.q = Q;
        end

        function out = step(o, t, y)
            tm = tic;
            y = y(:);
            q = o.q;
            v = max(y(16)/3.6, 1);
            qPitch = y(11)*pi/180;
            vw = v+(.325-.5069120586)*qPitch;
            kR = (.325*mean(y(14:15))*pi/30-vw)/max(vw, 1);
            kF = (.325*mean(y(12:13))*pi/30-vw)/max(vw, 1);
            util = 0;
            if o.muReady
                util = max(abs(o.cCore.lastForce)./max(1, 2*o.mu*o.cCore.lastLoad));
            end
            latOK = abs(y(4)) <= q.mu_max_ay_g && abs(mean(y(7:8))) <= q.mu_max_delta_deg && ...
                abs(y(6)) <= q.mu_max_roll_rate_degps && ...
                max(abs(o.cCore.lastAlpha))*180/pi <= q.mu_max_alpha_deg;
            probeOK = o.muReady && latOK && util <= q.mu_max_lateral_utilization;
            activeOld = o.muCore.active;
            if t >= q.mu_learning_end_s
                um = o.muCore.output;
                um(3) = 0;
                activeNew = false;
            else
                um = o.muCore.step(t, y([16, 14, 15, 12, 13, 17, 18, 9, 10, 11]));
                activeNew = o.muCore.active;
            end
            if ~activeOld && activeNew
                o.pulseValid = latOK;
            end
            if activeOld || activeNew
                o.pulseValid = o.pulseValid && latOK;
            end
            muAccept = um(3) > 0 && o.pulseValid;
            muReject = um(3) > 0 && ~o.pulseValid;
            if muAccept
                o.mu = um(1);
                o.K = um(2);
                o.muReady = true;
                o.cReady = false;
                o.epoch = o.epoch+1;
                o.lastMuTime = t;
            elseif muReject
                o.muCore.mu = o.mu;
                o.muCore.K = o.K;
                o.muCore.output(1:3) = [o.mu; o.K; 0];
            end
            if numel(o.muCore.eventLog) > o.lastMuEvents
                for j = o.lastMuEvents+1:numel(o.muCore.eventLog)
                    e = o.muCore.eventLog{j};
                    o.eventLog{end+1} = struct('kind', 'mu_attempt', 'time', t, 'core', e, ...
                        'pulseLateralEligible', o.pulseValid, 'accepted', muAccept, 'epoch', o.epoch, 'mu', ...
                        o.mu, 'K', o.K);
                end
                o.lastMuEvents = numel(o.muCore.eventLog);
            end
            muForC = o.mu;
            if o.muReady
                if isempty(o.cCore.feedbackMinimum)
                    % Discard the startup blocks once the first friction estimate is available.
                    o.cCore.blocks = [];
                    o.cCore.validPartial = false;
                end
                o.cCore.feedbackMinimum = q.C_min_blocks_after_mu;
                alphaLimit = q.C_max_alpha_over_mu_rad*muForC;
            else
                alphaLimit = q.bootstrapAlphaDeg*pi/180;
            end
            cAllowed = t >= q.C_learning_start_s && ~activeNew && ...
                max(abs(o.cCore.lastAlpha)) <= alphaLimit && ...
                max(abs(y(17:18))) < q.C_max_brake_torque_Nm && abs(kR) < q.C_max_rear_kappa && ...
                abs(kF) < q.C_max_front_kappa && max(abs(o.cCore.lastAlpha))*180/pi <= q.C_max_alpha_deg;
            u = [muForC; 1; double(muAccept); um(4:6)];
            o.cCore.step(t, y(1:15), u, cAllowed, o.epoch);
            cAccept = false;
            if numel(o.cCore.eventLog) > o.lastCEvents
                for j = o.lastCEvents+1:numel(o.cCore.eventLog)
                    e = o.cCore.eventLog(j);
                    cAccept = e.accepted;
                    if cAccept
                        o.cReady = true;
                        o.cEpoch = o.epoch;
                        o.lastCTime = t;
                    end
                    o.eventLog{end+1} = struct('kind', 'C_attempt', 'time', t, 'core', e, 'accepted', ...
                        cAccept, 'epoch', o.epoch, 'eligible', cAllowed);
                end
                o.lastCEvents = numel(o.cCore.eventLog);
            end
            state = double(o.muReady)+double(o.muReady && o.cReady && o.cEpoch == o.epoch);
            muAge = -1;
            cAge = -1;
            if isfinite(o.lastMuTime)
                muAge = t-o.lastMuTime;
            end
            if isfinite(o.lastCTime)
                cAge = t-o.lastCTime;
            end
            muLog = 0;
            if o.muReady
                muLog = o.mu;
            end
            out = [muLog; o.K; o.cCore.C; double(o.muReady); double(o.cReady); o.epoch; double(muAccept); ...
                double(cAccept); double(cAllowed); double(latOK); double(probeOK); double(activeNew); kF; ...
                kR; util; state; o.cEpoch; muAge; cAge; double(muReject); size(o.cCore.blocks, 1)];
            o.lastOutput = out;
            o.maxTime = max(o.maxTime, toc(tm));
        end
    end
end
