clear all;
addpath(genpath('C:\Users\Anirban\Desktop\Codes_Scripts_ImageProcessing'));

%
thickness=load("thickness.mat").thickness;
fr_start=thickness(1,2);
fr_end=max(thickness(:,2));

rot_steps=find(thickness(:,1)==thickness(1,1));
frame_interval=thickness(rot_steps(2),2)-thickness(rot_steps(1),2);

compile_properties_V1
%%

% t_thick=load("t_thick_1kPa_4.mat").t_thick_save;

x_data=1;
y_data=6;

scale_factor=0.33; % (µm) change when plotting for volumes
plot_factor=1;     %(to convert µm3 to nanoliters if needed)
time_scale=1;
time_correction=0;

P_app=1000;  % applied pressure

vid_start=min(t_thick(:,1)); 
vid_end=max(t_thick(:,1));


x_plot=t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),x_data)*time_scale+time_correction;
y_plot=(t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),y_data)*(scale_factor));
y_err1=(t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),y_data+1)*(scale_factor));

error_bar_area=5;
movmean_sample=1;
errorbar_capSize=0;
fig_case=true;

plot_compiled_parameters_V1;
% standardize_figure_V0;
%%

%%%% check from plot when pressure is applied or when the lumen radius starts to increase
t_start_fit=21; 
vid_end=max(t_thick(:,1));

sto=1;
store_E_strain=[];

h0=t_thick(find(t_thick(:,1)==t_start_fit),2)*scale_factor*10^-6;
R0=t_thick(find(t_thick(:,1)==t_start_fit),6)*scale_factor*10^-6;  


%%%%% elastic limit calculation

elastic_limit_radius=0.1; % 10 PERCENT

elastic_limit=min (find( (t_thick(:,6)-t_thick(find(t_thick(:,1)==t_start_fit),6))./t_thick(find(t_thick(:,1)==t_start_fit),6) >=elastic_limit_radius) );
t_end_fit=t_thick(elastic_limit,1);
 
time=(t_thick(find(t_thick(:,1)==t_start_fit):find(t_thick(:,1)==t_end_fit),1)-t_thick(find(t_thick(:,1)==t_start_fit),1))*time_scale;
radius_exp=t_thick(find(t_thick(:,1)==t_start_fit):find(t_thick(:,1)==t_end_fit),6)*scale_factor*10^-6;

R=[]; h=[]; stress=[]; err=[];

st=1;

%%%%% check radius vs time
% figure
% plot( time, radius_exp*10^6,'o','LineWidth',2);
% hold on

  for RH_fit=2e16:1e16:1.5e17
  
    for E_fit=1:50:10000 % Pa
          
        %%% thick shell
        
        E_star=E_fit*4/3* ((R0+h0)^3-R0^3)/(R0+h0)^3;
        K=4*pi*R0^3*RH_fit;
        eta_E=0;
               
        a = R/R0;
        a0=1;
        t=[];
               
        % tspan = [t_start_fit t_end_fit].*time_scale+time_correction;                
            
        %%%% thick shell
        dadt = @(t, a) ( P_app/ (K*a^2) - E_star/(K*a^2) * (a-1) );
    
        %%%% time span (seconds)
        tspan = [0 time(end)];   
    
        % ode45
        options = odeset('RelTol', 1e-14, 'AbsTol', 1e-14, 'MaxStep', 1);
        [t, a] = ode45(dadt, tspan, a0,options);
    
        R=a*R0;
        R_interp=interp1(t,R,time);
        err(st,:)=[RH_fit ; E_fit;  sum( abs( R_interp -  radius_exp))  ];
            
        st=st+1;
    
     end
    end

%%% best fit with minimal error
[val, idx]=min(err(:,3));

E_opt=err(idx,2);
RH_opt=err(idx,1);
R=[];

lambda=0.0108; %% taper angle in radians
L_max=1000;    %% length of pipette

A = RH_opt * 3*pi*lambda/128/10^-3;                       
B = lambda * L_max*10^-6 ;                                

d_var=1.0:0.00001:4;
d_var=d_var*10^-6;

%%%% calculate back the best-fit pipette diameter
Rh_func=[ d_var ; abs(1./(d_var.^3) - 1./ ( (B+d_var).^3)-A)];
diameter_pipette_opt=Rh_func(1, find( Rh_func(2,:) == min(Rh_func(2,:)) )) ;

%%%% calculate the best-fit elastic modulus
E_star=E_opt*4/3* ((R0+h0)^3-R0^3)/(R0+h0)^3;
K=4*pi*R0^3*RH_opt;


a0=1;
t=[];
R=[]; 

dadt = @(t, a) ( P_app/ (K*a^2) -  E_star/(K*a^2) * (a-1) );
 
%%%% visualize the fit
tspan=[0,max(tspan)+10];
options = odeset('RelTol', 1e-14, 'AbsTol', 1e-14, 'MaxStep', 1);
[t, a] = ode45(dadt, tspan, a0,options);

R=a*R0;

x_plot_fit=time ;
y_plot_fit=radius_exp;

store_E_strain(sto,:)=[elastic_limit_radius E_opt RH_opt diameter_pipette_opt min(err(:,3))/size(err,1)];

% subplot(1,5,1)
% plot((x_plot_fit),(y_plot_fit*10^6),'o','MarkerEdgeColor','b','LineWidth',2,'MarkerSize',8);
% hold on
%

figure

plot(time,radius_exp*10^6,'o','MarkerEdgeColor','b','LineWidth',2,'MarkerSize',8);
hold on
plot(t, R*10^6,'-','LineWidth',2,'Color',[elastic_limit_radius 1-elastic_limit_radius 0]);
text(max(t),max(R*10^6),sprintf('%0.2f',elastic_limit_radius));
hold all
title( strcat(' d=', sprintf('%.2f',diameter_pipette_opt*10^6), ', E=',int2str(E_opt),', RH=', sprintf('%.2e',RH_opt), ', P=', int2str(P_app), ' Pa' ),...
    'FontSize', 30);

% P_calc=P_app-4*pi.*R(1:end-1).^2.*diff(R)./diff(t)*RH_opt;
% 
% strain_calc=R(1:end-1)./R(1)-1;


%%%% lumen pressure and radial strain

P_acc=movmean(P_app-4*pi.*radius_exp(1:end-1).^2.*diff(radius_exp)./diff(time)*RH_opt,10);
strain_acc=radius_exp(2:end)./radius_exp(1)-1;

%%%% 
% figure
% plot(strain_acc,P_acc,'-o');


%%
savefig(strcat('elastic_limit_fixed_RH_thick_shell_=10%'));
exportgraphics(gcf, strcat('elastic_limit_fixed_RH_thick_shell_=10%','.emf'), 'ContentType', 'vector');

