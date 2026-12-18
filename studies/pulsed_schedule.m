function act = pulsed_schedule(x, nz, tpre, tmax)
%PULSED_SCHEDULE Bang-bang schedule from x = [m_1..m_nz, ton_1..ton_nz, dur_1..dur_nz]:
%   zone z is fully on (u = sign(m_z): cooling if m_z < -1/3, heating if m_z > 1/3, idle
%   otherwise) from ton_z to ton_z + dur_z (s, relative to pouring), off elsewhere.
%   The window grid is the union of all switching times.
%   Yogesh Mata, MECE 670 term project, RIT Dubai, Fall 2026.
m = x(1:nz); ton = x(nz+1:2*nz); dur = x(2*nz+1:3*nz); toff = min(ton + dur, tmax);
s = zeros(nz,1); s(m < -1/3) = -1; s(m > 1/3) = 1;
tw = unique([-tpre, max(ton,-tpre), toff, tmax]); tw = tw(tw >= -tpre & tw <= tmax);
nw = numel(tw) - 1; u = zeros(nz, nw);
for z = 1:nz
    for w = 1:nw
        tm = 0.5*(tw(w) + tw(w+1));
        if tm >= ton(z) && tm < toff(z), u(z,w) = s(z); end
    end
end
act = struct('tw', tw, 'u', u);
end
