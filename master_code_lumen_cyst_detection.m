clear all;
addpath(genpath('C:\Users\Anirban\Desktop\Codes_Scripts_ImageProcessing'));

% read files
Vid=VideoReader('1kpa inflation_deflation.avi');
Vid_Mask=VideoReader('MASK_MASK_Untitled-1.avi');

% VideoReader('MASK_hypoosmotic shock.avi');
% V_m=read(Vid,1);

folder_save=pwd;

%%
 
tic 

threshold_lumen_pos_interior=80;     % the lumen edge is beyond this radial position. 
threshold_lumen_intensity=40;        % the lumen edge (averaged over win_y) has a lower intensity than this threshold. 
threshold_thickness=20;              % the lumen edge is inside this radial position subtracted from the edge. 

pipette_position=980;                % to remove from the mask

intensity_gamma=4;                   % contrast enhancement
threshold_lumen_gradient=0.5*10^8;   % the lumen edge intensity should be above this threshold

erode_case=1;                        % erode mask if needed
erode_factor=4;

%%% should not be modified normally
win_size_y=20;
minima_prominence=3;
gauss_STD=1.8;
%%%

plot_intensity_scale=1.0;
ylim_grad_plot=threshold_lumen_gradient*4;
prominence=0.8*10^7;

%%% angular positions
rot_start=0;
rot_end=360; 
rot_interval=5;

%%% frame positions (depends on videos)
fr_start=1;
fr_end= 1996; 
frame_interval=10;

grad_check=false;   % plot the intensity
plot_flag=false;    % plot the final detection
flag_save=false;    % make plot_flag true to plot and save analyzed frames

V_rot_temp= [0;0];
pause_time_rot=1e-7;
pause_case=1;

technique = 'Lumen edge intensity';
analysis_method=1;

parameters=struct('threshold_lumen_pos_interior', threshold_lumen_pos_interior,'threshold_thickness',threshold_thickness,...
                  'threshold_lumen_intensity',threshold_lumen_intensity,'pipette_position',pipette_position, ...
                  'intensity_gamma',intensity_gamma,'threshold_lumen_gradient',threshold_lumen_gradient, ...
                  'rot_start',rot_start,'rot_end',rot_end,'rot_interval',rot_interval, ...
                  'fr_start',fr_start,'fr_end',fr_end,'frame_interval',frame_interval,...
                  'win_size_y',win_size_y,'minima_prominence',minima_prominence,'gauss_STD',gauss_STD,'technique',technique);


cyst_properties_detection_V1;


compile_properties_V1;

toc



%% to save the data

folder_save=pwd;
save(strcat(folder_save,'\thickness.mat'),"thickness"); 
save(strcat(folder_save,'\parameters.mat'),"parameters");  


%% plot_compiled_parameters_V1

%%%% column 2 is thickness,|| column 4 is outer radius || column 6 is inner
%%%% radius || column 8 is lumen volume || column 10 is cyst cellular volume.

x_data=1;
y_data=6;

vid_start=fr_start;
vid_end=1801;

scale_factor=0.33; % (µm) change when plotting for volumes
plot_factor=1;     %(to convert µm3 to nanoliters if needed)
time_scale=1;

x_plot=t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),x_data)*time_scale;
y_plot=(t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),y_data)*(scale_factor));
y_err1=(t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),y_data+1)*(scale_factor));

error_bar_area=4;
movmean_sample=1;
errorbar_capSize=0;
fig_case=true;

%
plot_compiled_parameters_V1;

%%