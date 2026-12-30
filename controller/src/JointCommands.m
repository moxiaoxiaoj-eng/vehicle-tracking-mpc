classdef JointCommands < handle
    properties
        cfg;
        lastSlip = 0;
        derivative = 0;
        cut = false;
        integral = 0;
        eligibleTime = 0;
        start = -Inf;
        kind = 0;
        nextRequest = 1;
        challengeDone = false;
        eventLog = {};
        last = -Inf;
        output = zeros(16, 1);
    end

    methods
        function o = JointCommands(cfg)
            o.cfg = cfg;
        end

        function [u, z] = step(o, t, y)
            if t <= o.last
                u = o.output(1:6);
                z = o.output;
                return;
            end
            o.last = t;
            c = o.cfg;
            v = y(1)/3.6;
            omega = mean(y(2:3))*pi/30;
            slip = max(0, 1-c.rearBrake.R*omega/max(v, 1));
            if t < .1
                slip = 0;
            end
            o.derivative = o.derivative+.001/(.01+.001)*((slip-o.lastSlip)/.001-o.derivative);
            o.lastSlip = slip;
            forecast = slip+c.rearBrake.preview*max(o.derivative, 0);
            if y(4) > 0
                o.eligibleTime = o.eligibleTime+.001;
            else
                o.eligibleTime = 0;
            end
            if o.kind > 0 && t >= o.start+.7
                o.kind = 0;
            end
            if o.kind == 0
                if ~o.challengeDone && t >= c.challengeStart
                    o.start = t;
                    o.kind = 2;
                    o.cut = false;
                    o.challengeDone = true;
                    o.eventLog{end+1} = struct('kind', 'challenge', 'time', t, 'request', c.challengeStart);
                elseif o.nextRequest <= numel(c.probeRequests) && t >= c.probeRequests(o.nextRequest) && ...
                    o.eligibleTime >= .2
                    o.start = t;
                    o.kind = 1;
                    o.cut = false;
                    o.eventLog{end+1} = struct('kind', 'probe', 'time', t, 'request', ...
                        c.probeRequests(o.nextRequest));
                    o.nextRequest = o.nextRequest+1;
                end
            end
            pressure = 0;
            if o.kind > 0
                o.cut = o.cut || forecast >= c.rearBrake.forecastLimit || slip >= c.rearBrake.slipLimit || ...
                    (o.kind == 1 && y(4) <= 0);
                zt = t-o.start;
                amplitude = c.rearBrake.amplitude;
                if o.kind == 2
                    amplitude = c.challengeAmplitude;
                end
                nominal = amplitude*max(0, min([1, zt/c.rearBrake.rise, ...
                    (2*c.rearBrake.rise+c.rearBrake.hold-zt)/c.rearBrake.rise]));
                if ~o.cut
                    pressure = nominal;
                end
            end
            angle = interp1(c.steerTime, c.steerDeg, t, 'linear', 0);
            th = 0;
            if t >= 2.4 && c.speedHold && o.kind == 0
                err = c.kph/3.6-v;
                th = min(.5, max(0, .10+.12*err+o.integral));
                if th > 0 && th < .5
                    o.integral = o.integral+.001*.08*err;
                end
            end
            if t >= c.plannedStart
                angle = interp1(c.plannedSteerTime, c.plannedSteerDeg, t, 'linear', 0);
                pressure = interp1(c.plannedBrakeTime, c.plannedBrakePressure, t, 'linear', 0);
                if ~c.trackingSpeedHold
                    th = c.plannedThrottle;
                end
            end
            u = [angle; angle; th; 0; pressure; pressure];
            pending = double(o.nextRequest <= numel(c.probeRequests) && ...
                t >= c.probeRequests(o.nextRequest));
            z = [u; slip; forecast; o.derivative; double(o.cut); o.kind; max(-1, o.start); o.nextRequest; ...
                pending; y(4); o.eligibleTime];
            o.output = z;
        end
    end
end
