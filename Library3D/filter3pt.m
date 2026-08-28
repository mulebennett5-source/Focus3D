function gf = filter3pt(f,dt,N)

gf = ((1+cos(2*pi*f*dt))/2).^N;