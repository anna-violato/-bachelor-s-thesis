function dy = mod2b(T,y,FLAG,struct)

dy = NaN(size(y));

% struct.kFE = struct.VmaxFE*(y(2))^struct.q/(struct.KmaxFE^struct.q+(y(2))^struct.q);
struct.kEF = struct.VmaxEF*(y(3))^(struct.q-1)/(struct.KmaxEF^struct.q+(y(3))^struct.q);
% struct.kFE = (struct.VmaxFE*(y(2)+y(3))^struct.q)/(struct.KmaxFE^struct.q+(y(2)+y(3))^struct.q);

% Model 
% CE
dy(1)= struct.kEF*struct.Vic/struct.Vec*y(2) -struct.kFE*y(1);

% CF
dy(2)= struct.kFE*struct.Vec/struct.Vic*y(1) -struct.kEF*y(2) -struct.kBF*y(2);

% CB
dy(3)= struct.kBF*y(2);
