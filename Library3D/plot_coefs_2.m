figure(141);clf
plot(time,sqrt(C(2,:)),'b')
hold on
plot(time,sqrt(C(3,:)),'r')
title ('underscore_wanted','Interpreter','none')
title ([ifile ': Standard Deviation of r and f'])
xlabel('Time (s)')
ylabel('Diagnostic')
legend('sqrt(RR)','sqrt(FF)')
grid on
axis tight
hold off
saveas(gcf,[outfile '_rfsdev'],figType)

figure(142);clf
plot(time,C(9,:),'c')
hold on
plot(time,C(7,:),'g')
plot(time,C(8,:),'m')
grid on
axis tight
ylim([-1 1])
legend('location','northeast')
legend('C_R_F','C_A_R','C_A_F')
hold off
title ('underscore_wanted','Interpreter','none')
title (ifile)
saveas(gcf,[outfile '_correl'],figType)

den        = 1-C(9,:).^2;
dar        = C(7,:)-C(9,:).*C(8,:);
daf        = C(8,:)-C(9,:).*C(7,:);

figure(143);clf
plot(time,den,'c')
hold on
plot(time,dar./den,'b')
plot(time,daf./den,'r')
grid on
axis tight
legend('location','northeast')
legend('Denom','Diff-AR','Diff-AF')
hold off
title ('underscore_wanted','Interpreter','none')
title (ifile)
saveas(gcf,[outfile '_correl2'],figType)

figure(144);clf
plot(time,N,'b')
hold on
plot(time(1:end-1),1000*diff(time),'r')
grid on
axis tight
legend('location','northeast')
legend('N','Delta-t (msec)')
hold off
title ('underscore_wanted','Interpreter','none')
title (ifile)
saveas(gcf,[outfile '_Ndt'],figType)
