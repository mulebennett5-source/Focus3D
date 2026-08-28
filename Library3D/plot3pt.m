dt   = 1/16;
nyq  = 1/(2*dt);
df   = nyq/100;
f    = 0:df:nyq;

f3pt = filter3pt(f,dt,48);

figure(1);clf
plot(f,f3pt)
axis tight; grid on
