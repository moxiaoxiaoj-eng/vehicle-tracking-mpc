function [hit, value] = jump_update(o, s)
    hit = 0;
    value = o.mu;
    q = o.jumpConfig;
    n = q.fast_samples;
    if o.count == 1
        o.voteCount = 0;
        o.voteSign = 0;
    end
    if ~o.armed || o.count < n
        return
    end
    slots = mod((o.count-n:o.count-1), size(o.cost, 1))+1;
    short = sum(o.cost(slots, :), 1);
    [v, k] = min(short);
    mu = o.grid(k);
    [~, k0] = min(abs(o.grid-o.mu));
    support = o.grid(short <= v+3.84);
    direction = sign(mu-o.mu);
    strong = k > 1 && k < numel(o.grid) && abs(mu-o.mu)+1e-12 >= q.min_jump && short(k0)-v >= q.gain && ...
        support(end)-support(1) <= q.width+1e-12 && v/n <= 9 && abs(s.ay) >= .30*9.80665*mu;
    if strong
        if o.voteSign == direction
            o.voteCount = o.voteCount+1;
        else
            o.voteCount = 1;
            o.voteSign = direction;
        end
    else
        o.voteCount = 0;
        o.voteSign = 0;
    end
    if o.voteCount >= q.consecutive
        hit = direction;
        value = mu;
        keep = o.cost(slots, :);
        ay = o.recentAy(slots);
        o.cost(:) = 0;
        o.cost(1:n, :) = keep;
        o.total = sum(keep, 1);
        o.count = n;
        o.recentAy(:) = 0;
        o.recentAy(1:n) = ay;
        o.voteCount = 0;
        o.voteSign = 0;
    end
end
