classdef EngineeringCommands < handle
    properties
        core;
        cfg;
        last = -Inf;
        front = 0;
        sw = 0;
        output = zeros(16, 1);
        eventLog = {};
        coreEvents = 0;
        goal = 0;
        startFront = 0;
        startTime = -Inf;
        velocity = 0;
        activeRamp = false;
    end

    methods
        function o = EngineeringCommands(c)
            o.cfg = c;
            o.core = JointCommands(c);
        end

        function [u, z] = step(o, t, y)
            if t <= o.last
                u = o.output(1:6);
                z = o.output;
                return;
            end
            dt = .001;
            if isfinite(o.last)
                dt = t-o.last;
            end
            o.last = t;
            c = o.cfg;
            [u, z] = o.core.step(t, y(1:4));
            desired = u(1);
            if t >= c.controlStart
                if o.activeRamp
                    elapsed = max(0, min(t-o.startTime, c.commandPeriod));
                    o.front = o.startFront+o.velocity*elapsed;
                end
                desired = y(5)*180/pi;
                if ~o.activeRamp || abs(desired-o.goal) > 1e-12
                    o.startFront = o.front;
                    o.startTime = t;
                    o.goal = desired;
                    o.velocity = max(-c.maxCommandFrontRateDegps, min(c.maxCommandFrontRateDegps, ...
                        (desired-o.front)/c.commandPeriod));
                    o.activeRamp = true;
                end
            else
                o.front = max(o.front-c.maxCommandFrontRateDegps*dt, ...
                    min(o.front+c.maxCommandFrontRateDegps*dt, desired));
            end
            sw = interp1(c.steerMap.frontDeg, c.steerMap.SWdeg, o.front, 'pchip', 'extrap');
            dsw = (sw-o.sw)/dt;
            o.sw = sw;
            u(1:2) = [sw; dsw];
            z(1:6) = u;
            o.output = z;
            if numel(o.core.eventLog) > o.coreEvents
                for j = o.coreEvents+1:numel(o.core.eventLog)
                    o.eventLog{end+1} = o.core.eventLog{j};
                end
                o.coreEvents = numel(o.core.eventLog);
            end
        end
    end
end
