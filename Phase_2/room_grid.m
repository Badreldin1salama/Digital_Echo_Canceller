function hc = room_grid(tau,a,Fa)
%ROOM_GRID Sum paths in coincident grid cells. hc already includes dt.
    hc = accumarray(round(tau(:)*Fa)+1,a(:));
end
