clear all
close all
clc

%T=readtable('MM1r_200nM_final.xlsx');
T=readtable(['MM1r_450nM_final.xlsx']);

struct.D = 450; %nM

for i=1:6
figure(i)
TIME=unique(T.TIME);

    switch i
        case 1 % AREE CELLULE
            data = T.AREA;
            my_title = 'AREA CELLULE';
            my_ylabel = 'area []';
        case 2 % INTENSITA'
            data = T.INT;
            my_title = 'INTENSITA';
            my_ylabel = 'intensità []';
        case 3 % INTENSITA' AL NETTO DEL BKGRND
            data = T.INT_BKGRND;
            my_title = 'INTENSITA AL NETTO DEL BACKGROUND';
            my_ylabel = 'intensità []';
        case 4 % CONCENTRAZIONI NON NORMALIZZATE
            data = T.CONC;
            my_title = 'CONCENTRAZIONI NON NORMALIZZATE';
            my_ylabel = 'concentrazioni [nM]';
        case 5 % CONCENTRAZIONI NORMALIZZATE
            C_180 = nanmean(T(contains(T.FIELD_ID,'T180'),:).CONC); % concentrazione media di fine uptake
            mean_210_1=nanmean(T(contains(T.FIELD_ID,'E3_T210'),:).CONC);
            mean_210_2=nanmean(T(contains(T.FIELD_ID,'E4_T210'),:).CONC);
            mean_210_3=nanmean(T(contains(T.FIELD_ID,'E5_T210'),:).CONC);
            C_210_max = max([mean_210_1 mean_210_2 mean_210_3]); % concentrazione massima di rilascio iniziale
            f = C_210_max/C_180; % fattore di normalizzazione
            pat = ["T210","T240" ,"T270", "T300", "T330", "T360" ,"T420", "T480"];
            CONC_NORM = (T(contains(T.FIELD_ID,pat),:).CONC)./f; % Divido i valori di concentrazione della fase di release per f
            pat_1 = ["T0","T20","T40","T60","T80","T100", "T120", "T140", "T160", "T180"];
            CONC_NONNORM = (T(contains(T.FIELD_ID,pat_1),:).CONC);
            T.CONC_NORM = cat(1, [NaN], CONC_NONNORM, CONC_NORM); % unione valori non normalizzati e normalizzati
            data = T.CONC_NORM;
            my_title = 'CONCENTRAZIONI NORMALIZZATE';
            my_ylabel = 'concentrazioni [nM]';

  case 6 %CONCENTRAZIONI NORMALIZZATE_2 
            % shift sottraendo a tutta la fase di release la differenza tra la media a 180min e la media max a 210
            f_2 =  C_210_max-C_180; % fattore di normalizzazione
             CONC_NORM_2 = (T(contains(T.FIELD_ID,pat),:).CONC) - f_2.*diag(ones(length(T(contains(T.FIELD_ID,pat),:).CONC))); %shift dati in basso
             T.CONC_NORM_2 = cat(1, [NaN], CONC_NONNORM, CONC_NORM_2); % unione valori non normalizzati e normalizzati
             data = T.CONC_NORM_2;
             my_title = 'CONCENTRAZIONI NORMALIZZATE SHIFTATE';
             my_ylabel = 'concentrazioni [nM]';                   
    end

    plot(T.TIME,data, 'o')
    title(my_title)
    xlabel('tempo [min]')
    ylabel(my_ylabel)
    hold on
    for k=1:length(TIME)
       M(k,1)=nanmean(data(T.TIME==TIME(k)));
       SD(k,1)=nanstd(data(T.TIME==TIME(k)));
    end
    plot(TIME,M,'k-','LineWidth',1.5)
    hold on
    plot(TIME,M+SD,'m-','LineWidth',1.5)
    hold on 
    plot(TIME,M-SD,'m-','LineWidth',1.5)
    legend('valori singoli','media dati','media +/- SD')
end

for k=1:length(TIME)
       struct.M(k,1)=nanmean(T.CONC_NORM(T.TIME==TIME(k)));
end

figure(7)
hold on
figure(8)
hold on
my_legend = {'Exp1','Exp2','Exp3', 'Exp4', 'Exp5'};
for ind_exp = 1:length(my_legend)
    switch ind_exp
        case 1
            my_field = 'E1';
            my_linestyle = 'mo';
            x_offset = 0;
        case 2
            my_field = 'E2';
            my_linestyle = 'ko';
            x_offset = 5;
        case 3
            my_field = 'E3';
            my_linestyle = 'r^';
            x_offset = 0;
        case 4
            my_field = 'E4';
            my_linestyle = 'g^';
            x_offset = 5;
        case 5
            my_field = 'E5';
            my_linestyle = 'b^';
            x_offset = 10;
    end    
    T_Exp = T(contains(T.FIELD_ID,my_field),:);

s = 1 ;
for k=1:length(unique(T.TIME))
        mean_Exp(s,ind_exp) = nanmean(T_Exp.CONC_NORM(T_Exp.TIME==TIME(k)));
        time_Exp(s,ind_exp) = TIME(k);
        s=s+1;
end

    figure(7)
    plot(T_Exp.TIME+x_offset, T_Exp.CONC, my_linestyle)
    figure(8)
    plot(T_Exp.TIME+x_offset, T_Exp.CONC_NORM, my_linestyle)
    end

figure(7)
legend(my_legend)
title('CONCENTRAZIONI DEI TRE ESPERIMENTI' )
xlabel('tempo [min]')
ylabel('concentrazioni [nM]')
figure(8)
legend(my_legend)
title('CONCENTRAZIONI NORMALIZZATE DEI TRE ESPERIMENTI' )
xlabel('tempo [min]')
ylabel('concentrazioni [nM]')

% creo vettore unico media per ogni esperimento
k=1;
 for i = 1:length(mean_Exp)
     for j = 1:5 
         if(~isnan(mean_Exp(i,j)))  
             struct.mean_per_exp(k) = mean_Exp(i,j);
             struct.time_per_exp(k) = time_Exp(i,j); 
             k = k+1;
         end
     end
 end
 struct.mean_per_exp = struct.mean_per_exp'; 
 struct.time_per_exp = (struct.time_per_exp/60)'; 

%% extracellulare
% %calcolate come intra 
% T.CONC_EXTRA = (T.BKGRND - 12944*diag(ones(length(T.BKGRND))))./10,548; 
% figure
% plot(T.TIME, T.CONC_EXTRA, 'o')
%  hold on
%     for k=1:length(TIME)
%        M(k,1)=nanmean(T.CONC_EXTRA(T.TIME==TIME(k)));
%        SD(k,1)=nanstd(T.CONC_EXTRA(T.TIME==TIME(k)));
%     end
%     plot(TIME,M,'k-','LineWidth',1.5)
%     hold on
%     plot(TIME,M+SD,'m-','LineWidth',1.5)
%     hold on 
%     plot(TIME,M-SD,'m-','LineWidth',1.5)
%     legend('valori singoli','media dati','media +/- SD')
%% dati aggregati per NPD

% media di ogni campo (ogni tempo ha 2/3 esperimenti per cui ci sono 4/5 tempi)
mean_Field = [];

my_legend_2 = {'Exp1','Exp2','Exp3', 'Exp4', 'Exp5'};
for ind_exp_2 = 1:length(my_legend_2)
    switch ind_exp_2
        case 1
            my_field = 'E1';
        case 2
            my_field = 'E2';
        case 3
            my_field = 'E3';
        case 4
            my_field = 'E4';
        case 5
            my_field = 'E5';
    end    
    T_Exp_2 = T(contains(T.FIELD_ID,my_field),:);


my_legend_3 = {'Field1','Field2','Field3', 'Field4', 'Field5'};
for ind_exp_3 = 1:length(my_legend_3)
    switch ind_exp_3
        case 1
            my_field_3 = '_1';
            offset=0;
        case 2
            my_field_3 = '_2';
            offset=5;
        case 3
            my_field_3 = '_3';
            offset=10;
        case 4
            my_field_3 = '_4';
            offset=15;
        case 5
            my_field_3 = '_5';
            offset=20;
    end    
    T_Exp_1 = T_Exp_2(contains(T_Exp_2.FIELD_ID,my_field_3),:);

s = 1 ;
for k=1:length(unique(T.TIME))
        mean_Field(s,ind_exp_2+offset) = nanmean(T_Exp_1.CONC_NORM(T_Exp_1.TIME==TIME(k)));
        time_Field(s,ind_exp_2+offset) = TIME(k);
        s=s+1;
end
end
end

% creo vettore unico media per ogni campo
k=1;
for i = 1:18
      for j = 1:25 
          if(~isnan(mean_Field(i,j)))  
              struct.mean_per_field(k)= mean_Field(i,j);
              struct.time_per_field(k) = time_Field(i,j); 
              k = k+1;
          end
      end
  end
 
 struct.mean_per_field = struct.mean_per_field';
 struct.time_per_field =(struct.time_per_field/60)';
 
%% NPD
% creo vettore di dati unico (NPD) della concentrazione intracellulare per
% ogni singola cellula

k=1;
for i= 1:length(T.CONC_NORM)
        z(k) = T.CONC_NORM(i);
         struct.t(k) = T.TIME(i);
        k=k+1;
        if(isnan(z(k-1)))
            k=k-1;
    end
end
struct.z = z';

%calcolo SD dall'errore di misura addittivo assegnato (= a 1)

struct.t = (struct.t/60)'; % hr

save('dati_MM1R.mat','struct')

