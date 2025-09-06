warning off
clear all
close all
clc

load dati_MM1R.mat 


%% valori iniziali
% caratteristiche della coltura di celle
struct.cell_count = 50000;
struct.cell_diameter = 13e-3; % mm
struct.cell_volume = 4/3*pi*(struct.cell_diameter/2)^3; % uL
struct.t_enduptake = 180/60; % hr
struct.Vic = struct.cell_volume*struct.cell_count; % uL
struct.Vec = 100; % uL

% parametri iniziali
i=2;
switch i
    case 1
        struct.mod_fun = 'mod2';
    case 2
        struct.mod_fun = 'mod2b';
end

switch struct.mod_fun
    case {'mod2'}
        vn_est = {'kEF','kFE','kFB'};
        p0 = [
            1e-4    % kEF [hr^-1]
            0.8     % kFE [hr^-1]
            1e-1    % kFB [hr^-1]
            ];
    case {'mod2b'}
       vn_est = {'kFE','VmaxEF','KmaxEF','kBF'};           
        %p0 = [5.0652e-04; 5.1364e+05; 3200.5; 1.1419];
        p0=[7.5e-04; 264600; 1328; 0.875];
end
struct.vn_est = vn_est;

% mod2b identificato sia con q=1 e q=2
struct.q = 2;

struct.mup = p0;
struct.Sigmap = diag(inf*ones(size(struct.mup)));
% p0_log = log(p0);
% struct.Lmup = p0_log;
% struct.LSigmap = diag(inf*ones(size(struct.Lmup)));  
struct.maxstep = 1/60;
struct.pdown = p0/100;
struct.pup   = p0*10;

 % lsqnonlin
 options=optimset('TolX',1e-6,'TolFun',1e-6);
     [p_est, WRSS, wres, EXITFLAG, OUTPUT, LAMBDA, jacobian ] = lsqnonlin('function_1',p0,struct.pdown,struct.pup,options,struct);
 
 J = full(jacobian);
 S = inv(J'*J);
 SD = sqrt(diag(S));
 cv_est = SD./p_est;
 cv_est = SD./p_est*100; % cv percentuale 
  
 % Residui pesati = wres 
 
 predizione = struct.z - wres;
 
 % plot dati e predizione
 figure(1)
 plot(struct.t, struct.z, 'o')
 hold on
 plot(unique(struct.t), struct.M,'^k','LineWidth',1.5)
 hold on
 plot(struct.t, predizione,'-r', 'LineWidth',1.5)
 ylim([-100 800])
 legend('dati', 'media dati', 'predizione')
 ylabel('DOXO intracellulare [nM]')
 xlabel('tempo [ore]')
 title('DATI E PREDIZIONE (NPD)')
 
 % plot media dei dati per istante temporale e predizione
 figure(2)
 plot(unique(struct.t), struct.M,'o',struct.t, predizione,'-')
 legend('media dati', 'predizione')
 ylabel('DOXO intracellulare [nM]')
 xlabel('tempo [ore]')
 title('DATI MEDI E PREDIZIONE')

%% NAD - NPD con dati medi
%vettore dei dati medi per ogni istante temporale
struct.Mean = [0	66.1140846900000	90.3483621550000	101.667147100000	121.970022750000	127.407130000000	150.718057100000	127.027381000000	155.557635600000	152.257434950000	151.568854433333	138.773065500000	128.524932100000	138.918000600000	138.182263666667	133.257746633333	139.183321066667	126.586901166667]';

time_NAD = unique(struct.t);
struct.t = time_NAD;
struct.z = struct.Mean;

options=optimset('TolX',1e-6,'TolFun',1e-6);
    [p_est_1, WRSS, wres, EXITFLAG, OUTPUT, LAMBDA, jacobian ] = lsqnonlin('function_1',p0,struct.pdown,struct.pup,options,struct);

J = full(jacobian);
S = inv(J'*J);
SD = sqrt(diag(S));
cv_est_1 = SD./p_est_1;
cv_est_1 = SD./p_est_1*100; % cv percentuale 
 
% Residui pesati = wres 

predizione = struct.z - wres;

% plot dati e predizione
figure(3)
plot(struct.t, struct.z, 'o')
hold on
plot(struct.t, predizione,'-r', 'LineWidth',1.5)
legend('media dati', 'predizione')
ylabel('DOXO intracellulare [nM]')
xlabel('tempo [ore]')
title('DATI E PREDIZIONE (NAD)')

%% NPD con media di ogni esperimento (quindi punti duplicati in uptake e triplicati in rilascio)


struct.t = struct.time_per_exp;
struct.z = struct.mean_per_exp;

options=optimset('TolX',1e-6,'TolFun',1e-6);
    [p_est_2, WRSS, wres, EXITFLAG, OUTPUT, LAMBDA, jacobian ] = lsqnonlin('function_1',p0,struct.pdown,struct.pup,options,struct);

J = full(jacobian);
S = inv(J'*J);
SD = sqrt(diag(S));
cv_est_2 = SD./p_est_2;
cv_est_2 = SD./p_est_2*100; % cv percentuale 
 
% Residui pesati = wres 

predizione = struct.z - wres;

% plot dati e predizione
figure(4)
plot(struct.t, struct.z, 'o')
hold on
plot(struct.t, predizione,'-r', 'LineWidth',1.5)
legend('media dati', 'predizione')
ylabel('DOXO intracellulare [nM]')
xlabel('tempo [ore]')
title('DATI E PREDIZIONE (NPD - media per esperimento)')



%% NPD con media di ogni campo 


struct.t = struct.time_per_field;
struct.z = struct.mean_per_field;

options=optimset('TolX',1e-6,'TolFun',1e-6);
    [p_est_3, WRSS, wres, EXITFLAG, OUTPUT, LAMBDA, jacobian ] = lsqnonlin('function_1',p0,struct.pdown,struct.pup,options,struct);

J = full(jacobian);
S = inv(J'*J);
SD = sqrt(diag(S));
cv_est_3 = SD./p_est_3;
cv_est_3 = SD./p_est_3*100; % cv percentuale 
 
% Residui pesati = wres 

predizione = struct.z - wres;

% plot dati e predizione
figure(5)
plot(struct.t, struct.z, 'o')
hold on
plot(struct.t, predizione,'-r', 'LineWidth',1.5)
legend('media dati', 'predizione')
ylabel('DOXO intracellulare [nM]')
xlabel('tempo [ore]')
title('DATI E PREDIZIONE (NPD - media per campo)')

p_est_tot = [p_est_1, p_est_2, p_est_3, p_est];



