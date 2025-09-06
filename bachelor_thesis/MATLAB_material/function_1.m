function [obj_fun,struct] = function_1(pars,struct);
%% Load Parameter
vn_est = struct.vn_est;

for ind_par = 1:length(pars)
    % struct.(vn_est{ind_par}) = exp(pars(ind_par));
    struct.(vn_est{ind_par}) = pars(ind_par);
end
% mup = struct.Lmup;
% Sigmap = struct.LSigmap;
mup = struct.mup;
Sigmap = struct.Sigmap;
    
data = [];
pred = [];
doxic_full = [];

%% Load Data
doxic  = struct;
D = struct.D;

%% Initial Conditions    
%             x02 = struct.doxicb;
%             x03 = 0;
%             struct.kFE = struct.VmaxFE*(x02+x03)^struct.q/(struct.KmaxFE^struct.q+(x02+x03)^struct.q);
%             x01 = struct.kFE*struct.Vic/struct.Vec*x02/struct.kEF;
%             x0 = [D+x01; x02; x03];
x0 = [D      % CE(0)
      0      % CF(0)
      0      % CB(0)         
      ];
        
%% System Simulation
t_span = struct.t(1):1/60:struct.t(end);
struct.options=odeset('AbsTol',1e-8,'MaxStep',struct.maxstep);

T = [];%t_span;
Y = [];%NaN(length(t_span),length(x0));

for ind_step = 1:2
    switch ind_step
        case 1 % da 0 a 3 ore
            t_span = struct.t(1):1/60:struct.t_enduptake; % hrs 
        case 2 % da 3 a 8 ore
            switch struct.mod_fun
                 case {'mod2', 'mod2b'}
                    x0 = [0; YY(end,2:3)'];                      
            end
        t_span = struct.t_enduptake:1/60:struct.t(end); % hrs
    end
    [TT,YY] = ode45(struct.mod_fun, t_span, x0, struct.options, struct);
    T = [T;TT]; %vettore tempi
    Y = [Y;YY]; %matrice degli stati
end 

[T, it, ~] = unique(T);
Y = Y(it,:);
y = interp1(T, Y, doxic.t);
%y2 = interp1(T, Y, doxec.time);

%%% why y and y2 same?

%% Model Prediction
doxic.pred = y(:,2)+y(:,3);
doxic_full_tmp = Y(:,2)+Y(:,3);
%doxec.pred = y2(:,1);

%% Objective Function
data = [data; doxic.z;];
pred = [pred; doxic.pred;];
doxic_full = [doxic_full, doxic_full_tmp];
struct.pred = pred;

%% Plot
figure(99)
XLIM = [0 struct.t(end)*1.25];
passo = 0.1;
x_offset = .75;

% intracellular DOX
% s1 = subplot(2,2,1);
p1 = plot(unique(struct.t), struct.M,'ko');
% p1 = errorbar(struct.v(ind_v).doxic.time,struct.v(ind_v).doxic.values,struct.v(ind_v).doxic.SD,'ko');
hold on
p11 = plot(T,doxic_full,'r-');
switch struct.mod_fun
    case {'mod2', 'mod2b'}
        p12 = plot(T,Y(:,2),'-.b');
        p13 = plot(T,Y(:,3),'--g');
end
hold off

xlim(XLIM)
ylabel('DOXO intracellulare [nM]')
xlabel('time [hrs]')
legend([p12,p13,p11],{'free','bound','total'})
title('MM1R DOXO')

%% Residual and Obj function
res = data-pred;
wres = res;
obj_fun=[wres];
%  res = res.*struct.posterior_weight;

% switch struct.flag.meas_error
%     case {1 2}  %-------------------- SD/CV unknown -----------------------
%         struct.vet_B = ones(size(data));
%         struct.var_B = struct.vet_B.^2;
% 
%         wres = res./struct.vet_B;
% 
%         if struct.flag.useMAP
%             pos_bayes = find(isinf(diag(Sigmap))==0);
%             var_bayes = diag(ISP);
% 
%             wres = wres*10;
%             sigma_2 = (1/length(wres))*(wres'*wres);    % scalar
% 
%             obj_fun_temp=[
%                 wres/sqrt(sigma_2);                     % WRSS normalized term
%                 sqrt(log(sigma_2*struct.var_B));        % DATA VARIANCE term 
%                 sqrt((mup-pars)'*ISP*(mup-pars));       % BAYES
%                 % sqrt(log(var_bayes(pos_bayes)))         % BAYES VARIANCE term (Variance is of the lognormal distribution)
%                 ];
%         else
%           obj_fun=[
%                 wres;  	% WRES
%                 ];
%         end
%         
%     case {3 4}  %----------------------- SD/CV known --------------------------
%         % struct.SD = sqrt(struct.vet_B);\z
%         if ( struct.flag.meas_error == 4 && isequal(length(struct.vet_B),0))
%             switch struct.flag.AUC
%                 case 1 
%                     struct.vet_B = [struct.v(1).vet_B; struct.v(2).vet_B]; %Dosage
%                 case 2
%                     struct.vet_B = [PredictedDoxecIntegral.v(1).Pred; PredictedDoxecIntegral.v(2).Pred]; %Predicted
%                 case 3
%                     struct.vet_B = [RealDoxecIntegral.v(1).Real; RealDoxecIntegral.v(2).Real]; % measured
%             end
%         end
%         struct.SD = struct.vet_B;
% 
%         wres = res./struct.SD;
% 
%         if struct.flag.useMAP
%             obj_fun_temp=[
%                 wres;                                   % WRSS
%                 sqrt((mup-pars)'*ISP*(mup-pars));       % BAYES
%                 ];
%         else
%             obj_fun_temp=[
%                 wres;	% WRES
%                 ];
%         end
% end
%         
% 
%         obj_fun = obj_fun_temp;

pause(0.01)