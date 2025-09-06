function dy=mod2(T,y,FLAG,struct)

dy = NaN(size(y));

% CE = interp1q(struct.t,struct.doxec.values,T);
% CE = interp1(struct.t,struct.doxec.values,T,'next');

% Model 
% CE
dy(1)= struct.kFE*struct.Vic/struct.Vec*y(2) -struct.kEF*y(1);

% CF
dy(2)= struct.kEF*struct.Vec/struct.Vic*y(1) -struct.kFE*y(2) -struct.kFB*y(2);

% CB
dy(3)= struct.kFB*y(2);

% figure(999)
% hold on
% plot(T,y(2)+y(3),'ok',T,y(1),'*b')
