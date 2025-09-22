% Path to ROI ZIP file from ImageJ

clear all;
addpath(genpath('C:\Users\Anirban\Desktop\Codes_Scripts_ImageProcessing'));
roi_zip_path = 'labeled_rois.zip';  % ← change this

% Unzip into a temporary folder
temp_folder = 'G:\Jana\20250625\temp';
rmdir('temp', 's')
mkdir(temp_folder);
unzip(roi_zip_path, temp_folder);

% List all .roi files
roi_files = dir(fullfile(temp_folder, '*.roi'));

roiNames = {roi_files.name}';

% Extract numeric frame/object info from prefix
tokens = regexp(roiNames, '^f(\d+\.?\d*)_o(\d+\.?\d*)', 'tokens');

% Convert to numeric matrix
frameObj = cell2mat(cellfun(@(x) [str2double(x{1}{1}), str2double(x{1}{2})], tokens, 'UniformOutput', false));

% Sort by frame and then object
[~, idx] = sortrows(frameObj, [1 2]);

% Reorder names
roiNames_sorted = roiNames(idx);
rois_filed_sorted=roi_files(idx);

% Display result
disp(roiNames_sorted);


all_coords = cell(length(roi_files), 1);

% Loop through each ROI file

% figure
for k = 1:length(rois_filed_sorted)
    
    % pause
    roi_path = fullfile(temp_folder, strcat(rois_filed_sorted(k).name));
    roi = ReadImageJROI(roi_path);
    
    % Extract X, Y coordinates
    x = double(roi.mnCoordinates(:,1));
    y = double(roi.mnCoordinates(:,2));
    
    all_coords{k} = [x, y];  % Store in cell array
    all_coords(k,2)={rois_filed_sorted(k).name};

    % plot(x,-y,'Color',[k/220 0 1-k/220]);
    % axis equal;
    % hold all

    % pause;

end

% Example: Display coordinates from first ROI
% disp('Coordinates of first freehand line:');
%
%figure%
% Plot each freehand line in a different color

% Im_raw=tiffreadVolume("20250625.lif - Series008-2_actin.tif");
%
% figure
% imshow(Im_raw(:,:,30),'DisplayRange',[0 80],'Colormap',copper);

%
% Im_raw=tiffreadVolume("inflation_relaxation_1_actin-1.tif");
% Im_raw=tiffreadVolume("20250625-multi inflation_combined.tif");
%
% scale=0.3030303;
frame=1;
edge=1;
num_edges=20;
nPoints=20;
store_init_angle=1;
scale=1;
center_XY=[463 , 486]./scale;
figure

max_alpha=25;
max_bending=20;
% vid_frame=42;
% figure

addpath(genpath('C:\Users\Anirban\Desktop\Codes_Scripts_ImageProcessing'));
cmap_b=slanCM('blues',max_bending);

% cmap_b=hsv(max_bending);
cmap_a=slanCM('reds',max_alpha);

start_k=1;

for k = 740 %start_k:20:length(all_coords) %k =strat_k:strat_k+19     
        
    all_coords(k,3:4)=[{frame};{edge}]; %%%%%%%%%
      
    frame=frame+1;

    if mod(k,num_edges)==0
        frame=1;
        edge=edge+1;
        % vid_frame=vid_frame+2;
    end

    raw_points=([all_coords{k,1}]);

    diffs = diff(raw_points, 1, 1);
    dist = sqrt(sum(diffs.^2, 2));
    arcLength = [0; cumsum(dist)];
    
    % Create equally spaced query points along arc length
    queryPoints = linspace(0, arcLength(end), nPoints);
    
    % Interpolate x and y coordinates at query points
    xq = interp1(arcLength, raw_points(:,1), queryPoints, 'pchip');
    yq = interp1(arcLength, raw_points(:,2), queryPoints, 'pchip');
    
    % Output: nPoints x 2 array of resampled coordinates
    points = [xq', yq'];

    all_coords(k,5)={points}; %%%%%%%%%%

    
    %%% compute bending
    % -------------------------------------------
    s = zeros(size(points,1), 1);
    diffs = diff(points, 1, 1);
    segment_lengths = sqrt(sum(diffs.^2, 2));
    s(2:end) = cumsum(segment_lengths);

    % Compute tangents with respect to arc length
    dx_ds = gradient(points(:,1), s);
    dy_ds = gradient(points(:,2), s);
    dR = [dx_ds, dy_ds];
    tangent = dR ./ vecnorm(dR, 2, 2);  % Normalize row-wise (unit vectors)
    
    % Compute curvature
    dTx_ds = gradient(tangent(:,1), s);
    dTy_ds = gradient(tangent(:,2), s);
    dtangent = [dTx_ds, dTy_ds];
    curvature = vecnorm(dtangent, 2, 2);  % Magnitude of derivative
    
    % Total arc length
    arc_length = s(end) - s(1);
    
    % Arc-length-normalized total bending
    % total_bending(store_curv,:) =[num_frame num_edge sum(curvature .* gradient(s)) / arc_length];
    all_coords(k,6)={sum(curvature.^2 .* gradient(s)) * arc_length}; %%%%%%%%

    

    %%% tangent direction
    %---------------------------------------------
    %  Compute average tangent vector (unit vector) 
    Tangent = zeros(length(raw_points)-2, 2);
    for i = 2:length(raw_points)-1
        d = raw_points(i+1,:) - raw_points(i-1,:);
        Tangent(i-1, :) = d / norm(d);
    end
    avg_tangent = mean(Tangent, 1);
    avg_tangent = avg_tangent / norm(avg_tangent);  % unit tangent vector
    
    % --- Compute radial direction vector from center to edge center ---
    edge_center = mean(raw_points, 1);  % (x, y)


    % Compute distances from center to all points
    distances = sqrt(sum((points - center_XY).^2, 2));

    % Get apical point coordinates
    [~, idxNearest] = min(distances);
    apical_point = points(idxNearest, :);

    radial_vec_apical=apical_point - center_XY;  % vector from center to edge
    radial_vec_apical = radial_vec_apical / norm(radial_vec_apical);  % unit radial vector

    %Get basal point coordinates
    [~, idxFarthest] = max(distances);
    basal_point = points(idxFarthest, :);

    radial_vec_basal=basal_point - center_XY;  % vector from center to edge
    radial_vec_basal = radial_vec_basal / norm(radial_vec_basal);  % unit radial vector

     % --- Compute angle between BASAL AND APICAL using dot product ---
    cos_theta = dot(radial_vec_basal, radial_vec_apical);
    cos_theta = max(min(cos_theta, 1), -1);  % Clamp to [-1, 1] to avoid NaNs
    angle_deg = acosd(cos_theta);  % Always in [0, 180]
    
     % Determine sign using 2D cross product
    z = radial_vec_basal(1)*radial_vec_apical(2) - radial_vec_basal(2)*radial_vec_apical(1);
    sign_theta = sign(z);  % +1 for CCW, -1 for CW

    % Make angle acute
    if angle_deg > 90
        angle_deg = 180 - angle_deg;
        sign_theta = -sign_theta;  % Flip sign to reflect direction after mirroring
    end

    % Final signed, acute angle in degrees
    signed_angle = sign_theta * angle_deg;

 
    all_coords(k,7)={signed_angle}; %%%%%%%%% theta

    % radial_vec = edge_center - center_XY;  % vector from center to edge
    % radial_vec = radial_vec / norm(radial_vec);  % unit radial vector
    
    %--- Compute angle between aAVG TANGENT AND APICAL vectors using dot product ---
    cos_theta = dot(avg_tangent, radial_vec_apical);
    cos_theta = max(min(cos_theta, 1), -1);  % Clamp to [-1, 1] to avoid NaNs
    angle_deg = acosd(cos_theta);  % Always in [0, 180]

    % Determine sign using 2D cross product
    z = avg_tangent(1)*radial_vec_apical(2) - avg_tangent(2)*radial_vec_apical(1);
    sign_theta = sign(z);  % +1 for CCW, -1 for CW

    % Make angle acute
    if angle_deg > 90
        angle_deg = 180 - angle_deg;
        sign_theta = -sign_theta;  % Flip sign to reflect direction after mirroring
    end

    % Final signed, acute angle in degrees
    signed_angle = sign_theta * angle_deg;


    all_coords(k,8)={signed_angle}; %%%%%%%%% alpha
    
    % angle_rad_tangent = abs(rad2deg(atan2(avg_tangent(2), avg_tangent(1))));  % Angle from x-axis
    % 
    % % if (abs(angle_rad_tangent)>90)
    % %         angle_rad_tangent=180-angle_rad_tangent;
    % % end  
    % 
    
    % 
    % % angle_center_lumen_tip=abs(rad2deg(atan(  ( nearestPoint(2)-center_XY(2) ) / ( nearestPoint(1)-center_XY(1))   )));
    % 
    % angle_center_edge_center=abs(rad2deg(atan(  ( mean(raw_points(:,2)) -center_XY(2) ) / ( mean(raw_points(:,1))-center_XY(1) )   )));

    % pause  

     % if ( angle_center_edge_center>90)
     %    angle_center_edge_center=180- angle_center_edge_center;
     % end
    
     % dtheta =abs( atan2d(sind(angle_center_edge_center-angle_rad_tangent), cosd(angle_center_edge_center-angle_rad_tangent))); 
     % if dtheta > 90
     %    dtheta = 180 - dtheta;  % Fold into [0, 90]
     % end

    
     % radial_angle(k)=[angle_deg];
     % radial_angle_apico_basal(k)=[angle_deg];
    
   
     % Extract the first 4-digit number after double underscore
     tokens = regexp(all_coords(k,2), '__([0-9]{4})-', 'tokens');
     frame_original = str2double(tokens{1}{1});
           
     all_coords(k,9)={frame_original}; %%%%%%%%%%
     all_coords(k,10)={arc_length}; %%%%%%%%%

     


     % continue 
    color_idx = ceil(size(cmap_b,1) * (all_coords{k,6} / max_bending));
    if color_idx>20
        color_idx=20;

    this_color = cmap_b(color_idx, :);
    else
        this_color = cmap_b(color_idx, :);
    end

    hold all
    plot( raw_points(:,1)*scale, -raw_points(:,2)*scale,'-','LineWidth',8,'Color',[this_color 0.8]);
    hold on
    % plot(ceil(points(:,1)),ceil(points(:,2)),'-o','LineWidth',1,'Color','r','MarkerFaceColor','b','MarkerEdgeColor','none','MarkerSize',3);
    % hold all   
    % text(basal_point(1)+5,basal_point(2)+5,sprintf('%0.2f',all_coords{k,7}),'Color','g','FontSize',15);
    % hold on
    % text(basal_point(1)+15,basal_point(2)+15,sprintf('%0.2f',all_coords{k,7}),'Color','r','FontSize',10);
    % hold on
    % line([basal_point(1) center_XY(1) ],[basal_point(2) center_XY(2)],'Color','g','LineStyle',':');
    %   hold on
    % line([apical_point(1) center_XY(1) ],[apical_point(2) center_XY(2)],'Color','r','LineStyle',':');

    color_idx = ceil(size(cmap_a,1) * (abs(all_coords{k,7}) / max_alpha));
    this_color = cmap_a(color_idx, :);

    % hold on
    quiver(mean(points(:,1))*scale, -mean(points(:,2))*scale, avg_tangent(1)*20, -avg_tangent(2)*20,3, 'k', 'LineWidth',3,'Color',[this_color 0.1],'Alignment','head','AutoScale','on','MaxHeadSize',1);
    hold all
    axis equal
    % pause

    title(all_coords{k,4});

   


    %%% plot section   
    
    % subplot(1,2,1)
    % plot(all_coords{k,3},all_coords{k,7},'o','Color',[frame_original/50 0 1-frame_original/50]);
    % 
    %  hold on
    % plot(all_coords{k,7},all_coords{k,8}-all_coords{k,8},'s','Color',[frame_original/50 0.5 1-frame_original/50]);
    % hold all
    % pause
    
    
    % 
    % if k==1
    % 
    %  imshow(Im_raw(:,:,frame_original),'DisplayRange',[0 256],'Colormap',gray);
    %  hold on
    %  title(int2str(frame_original));
    % 
    % else if frame_original> all_coords{k-1,9}
    % 
    %  imshow(Im_raw(:,:,frame_original),'DisplayRange',[0 256],'Colormap',gray);
    %  hold on
    %  title(int2str(frame_original));
    % 
    % else
    % end
    % 
    % end   
    % 
    % hold all
    % plot( raw_points(:,1), raw_points(:,2),'-','LineWidth',2,'Color','w');
    % hold on
    % plot(ceil(points(:,1)),ceil(points(:,2)),'-o','LineWidth',1,'Color','r','MarkerFaceColor','b','MarkerEdgeColor','none','MarkerSize',3);
    % hold all   
    % text(basal_point(1)+5,basal_point(2)+5,sprintf('%0.2f',all_coords{k,8}),'Color','g','FontSize',15);
    % hold on
    % % text(basal_point(1)+15,basal_point(2)+15,sprintf('%0.2f',all_coords{k,7}),'Color','r','FontSize',10);
    % % hold on
    % line([basal_point(1) center_XY(1) ],[basal_point(2) center_XY(2)],'Color','g','LineStyle',':');
    %   hold on
    % line([apical_point(1) center_XY(1) ],[apical_point(2) center_XY(2)],'Color','y','LineStyle',':');
    % hold on
    % quiver(mean(points(:,1)), mean(points(:,2)), avg_tangent(1)*10, avg_tangent(2)*10, 5, 'y', 'LineWidth', 1);
    % hold all
    % 
    % 
    % pause(0.11)
    
    %%%% master function for edges
    
    % r     = sqrt(raw_points(:,1).^2 + raw_points(:,2).^2);
    % theta = atan2(raw_points(:,2), raw_points(:,1));          % in radians
    
    
    
    
    % p=polyfit(raw_points(:,1),raw_points(:,2),1);
    % theta=atan(p(1));
    % 
    % % Rotation matrix to straighten
    % R = [cos(-theta), -sin(-theta);
    %  sin(-theta),  cos(-theta)];
    % 
    % XY = [raw_points(:,1)'; raw_points(:,2)'];
    % XY_rot = R * XY;
    % 
    % % Translate so curve is centered on x-axis (mean y = 0)
    % y_rot = XY_rot(2,:);
    % y_rot = y_rot - mean(y_rot);
    % x_rot = XY_rot(1,:)-mean(XY_rot(1,:));
    % 
    % 
    % subplot(11,2,k)
    % 
    % plot(x_rot, y_rot, 'o','MarkerEdgeColor','none','MarkerFaceColor',[0.8 0.8 0.8]);
    % 
    % hold all
    % 
    % plot(raw_points(:,1)-mean(raw_points(:,1)),raw_points(:,2)-mean(raw_points(:,2)));
    % hold all
    
    
    
    % fit_spline=spline((points(:,1)),(points(:,2)));
    % x_dense = linspace(min((points(:,1))), max((points(:,1))), 200);
    % y_dense = ppval(fit_spline, x_dense);
    % % plot(x, y, 'ro', 'MarkerFaceColor', 'r', 'DisplayName','Data points');
    % hold on;
    % plot(x_dense, y_dense, 'b-', 'LineWidth', 1.5, 'DisplayName','Cubic spline'); 
    
    
    % 
    % fit_spline=polyfit(x_rot,y_rot,8);
    % x_dense = linspace(min(x_rot), max(x_rot), 200);
    % y_dense = polyval(fit_spline, x_dense);
    % plot(x_dense, y_dense, '-', 'Color', [all_coords{k,6}/25  0    1-all_coords{k,6}/25],'LineWidth',1);
    % 
    % hold all,
    % 
    % 
    % fit_spline_store(k,:)=fit_spline;
    % 
    % % ylim([-40,40]);
    % xlim([-60 60]);
    % 
    % title(sprintf('%0.2f',all_coords{k,6}));
    % 
    % XY = [points(:,1)'; points(:,2)'];
    % XY_rot = R * XY;
    % 
    % % Translate so curve is centered on x-axis (mean y = 0)
    % y_rot = XY_rot(2,:);
    % y_rot = y_rot - mean(y_rot);
    % x_rot = XY_rot(1,:)-mean(XY_rot(1,:));
    % 
    % 
    % plot(x_rot,y_rot,'o','MarkerFaceColor',[all_coords{k,6}/25  0    1-all_coords{k,6}/25],'MarkerEdgeColor','none','MarkerSize',4);
    
    % pause(0.1);
    
    % x_train=x_rot;
    % y_train=y_rot;
    % x_val=x_rot;
    % y_val=y_rot;
    % degrees = 1:7;
    % % figure
    % rmse = zeros(size(degrees));
    % for i = degrees
    %     [p, S, mu] = polyfit(x_train, y_train, i);
    %     y_pred = polyval(p, x_val, S, mu);
    %     rmse(i) = sqrt(mean((y_val - y_pred).^2));
    %     end
    % plot(degrees, rmse(degrees), '-o');
    % xlabel('Polynomial degree'); ylabel('Validation RMSE');
    % hold all
    % 
    % pause
    
    % if k>21
    %     break
    % end
    
    % break
    % store_bending
end
plot(center_XY(:,1)*scale,-center_XY(:,2)*scale,'+','MarkerSize',16,'LineWidth',5);
colormap(cmap_a);

%% extract strain data

addpath(genpath('C:\Users\Anirban\Desktop\Codes_Scripts_ImageProcessing'));

%
thickness=load("thickness.mat").thickness;
fr_start=thickness(1,2);
fr_end=max(thickness(:,2));

rot_steps=find(thickness(:,1)==thickness(1,1));
frame_interval=thickness(rot_steps(2),2)-thickness(rot_steps(1),2);

compile_properties_V1

%%%% get radius data
x_data=1;
y_data=6;

vid_start=min(t_thick(:,1));
vid_end=max(t_thick(:,1));

scale_factor=0.303; % (µm) change when plotting for volumes
plot_factor=1;     %(to convert µm3 to nanoliters if needed)
time_scale=1;
time_correction=0;

x_plot=(t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),x_data)+time_correction )*time_scale;

y_plot=(t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),y_data)*(scale_factor));
% y_plot=lumen_radius(:,2)./lumen_radius(1,2)-1;

y_err1=(t_thick(find(t_thick(:,1)==vid_start):find(t_thick(:,1)==vid_end),y_data+1)*(scale_factor));

lumen_radius=[t_thick(:,x_data) (t_thick(:,y_data)*(scale_factor)) (t_thick(:,y_data+1)*(scale_factor))];

error_bar_area=4;
movmean_sample=1;
errorbar_capSize=0;
fig_case=true;
%
plot_compiled_parameters_V1;

%%%% get radius data per frame
frames_interest=[all_coords{1:num_edges:end,9}]'; % find the suitable frames from the dataset
[validity,positions] = ismember(frames_interest, lumen_radius(:,1));

lumen_radius_interest=[lumen_radius(positions,:)] ;

strain_T0=load("strain_interest_frame_30_t0.mat").strain_interest_frame_30_t0;
radius_T0=strain_T0(2);

strain_interest=[lumen_radius_interest lumen_radius_interest(:,2)./radius_T0-1] ;

% strain_interest_frame_30_t0=strain_interest(1,:);

%%

% plot parameters as a function of the strain
store_bending=[];
strain_plot=[];
store_plot=1;

% relaxation_frames from 118 to 144
% inflation_frames from 30 to 60 (no straining in last 8 frames)


for frames=125:2:135
    
    % store_bending_frames=cell2mat(all_coords(1:num_edges:end,[3 4 6 7 8 9 10]));
  [val,idx] =find([all_coords{:,9}]==frames);

  store_bending(:,store_plot)=abs([all_coords{min(idx):max(idx),6}]);
  frames_actual(store_plot)=[all_coords{min(idx),9}];
  strain_plot(store_plot)=strain_interest(find(strain_interest(:,1)==[all_coords{min(idx),9}]),4);

    % store_bending= store_bending_frames(find(store_bending_frames(:,2)==frames),3);
store_plot=store_plot+1;
end

%
% figure
% errorbar(strain_plot,mean(store_bending),std(store_bending,[],1),'-o');
%
x_plot=strain_plot;
y_plot=mean(store_bending);
y_err1=std(store_bending,[],1);

error_bar_area=4;
movmean_sample=1;
errorbar_capSize=0;
fig_case=true;

x_data=1;
y_data=6;

plot_compiled_parameters_V1;
% violin(store_bending);
% ylim([-5,25]);
standardize_figure_V0
% ylim([-2,22]);
%%


figure
boxplot(fit_spline_store(:,6));

%%
x_train=x_rot;
y_train=y_rot;
x_val=x_rot;
y_val=y_rot;
degrees = 1:7;
% figure
rmse = zeros(size(degrees));
for i = degrees
    [p, S, mu] = polyfit(x_train, y_train, i);
    y_pred = polyval(p, x_val, S, mu);
    rmse(i) = sqrt(mean((y_val - y_pred).^2));
end
plot(degrees, rmse(degrees), '-o');
xlabel('Polynomial degree'); ylabel('Validation RMSE');
%%
all_coords_export=all_coords(1:320,3:8);

%% check for average tangent direction

figure; hold on; axis equal;

% Plot the curve
plot(raw_points(:,1), raw_points(:,2), '-o','MarkerSize',4,'MarkerFaceColor','b');

% Plot individual tangent vectors
for i = 2:length(raw_points)-1
    d = raw_points(i+1,:) - raw_points(i-1,:);
    d = d / norm(d);
    quiver(raw_points(i,1), raw_points(i,2), d(1), d(2), 10, 'r');
end

% Plot the average tangent from the curve center
center = mean(raw_points);
quiver(center(1), center(2), avg_tangent(1), avg_tangent(2), 10, 'k', 'LineWidth', 2);

legend('Curve', 'Local tangents', 'Average tangent');
title('Tangent Estimation and Averaging');

%%
figure
plot(store_arc_length(:,1),(store_arc_length(:,3)-store_arc_length(:,2)),'o');

%%

figure
% plot(store_arc_length(:,1),abs(store_arc_length(:,2)),'o');
histogram(abs(store_arc_length(:,2)), 'Normalization', 'pdf')

%% plot relative angle with time OR frame numbers
figure

for k = 1:num_edges

    edge_C=cell2mat(all_coords(k:num_edges:end,[4 6 7 8 9]));
    
    edge_C(:,5)=edge_C(:,4)-1;

    pos=find(edge_C(:,4)==78);
    edge_C(pos,5)=86;

    for i=edge_C(pos+1,1):edge_C(end,1)
    edge_C(i,5)=edge_C(i-1,5)+20;
    end

    pos=find(edge_C(:,4)==118);
    edge_C(pos,5)=486;

    for i=edge_C(pos+1,1):edge_C(end,1)
    edge_C(i,5)=edge_C(i-1,5)+20;
    end

   

    plot(edge_C(1:10,1),movmean(edge_C(1:10,3),1),'-','LineWidth',5,'Color',[edge_C(1,3)./max_angle 0 1-edge_C(1,3)./max_angle]);
    hold all
    legendEntries{k} = [sprintf('%0.2f',edge_C(1,3))];
pause

end
legend(legendEntries);


%% plot as subplots with frame numbers
max_angle=80;
figure
for k = 1:num_edges

    edge_C=cell2mat(all_coords(k:num_edges:end,[4 6 7 8]));
    
    edge_C(:,5)=edge_C(:,4)-1;

    pos=find(edge_C(:,4)==78);
    edge_C(pos,5)=86;

    for i=edge_C(pos+1,1):edge_C(end,1)
    edge_C(i,5)=edge_C(i-1,5)+20;
    end

    pos=find(edge_C(:,4)==118);
    edge_C(pos,5)=486;

    for i=edge_C(pos+1,1):edge_C(end,1)
    edge_C(i,5)=edge_C(i-1,5)+20;
    end

    subplot(num_edges/2,2,k)
    plot(edge_C(:,5),edge_C(:,2)./edge_C(1,2)-1,'-','LineWidth',3,'MarkerSize',4,'Color',[edge_C(1,3)./max_angle 0 1-edge_C(1,3)./max_angle]);
    hold all
    ylim([0 4.5]);
    title(strcat(int2str(k), ', ', sprintf('%0.2f',edge_C(1,3))) )
    % legendEntries{k} = [sprintf('%0.2f',edge_C(1,3))];
% pause

end


%%
figure
plot(store_bending_tilt(:,1),store_bending_tilt(:,2),'o');


%% plot as subplots with strain

figure
for k = 1:num_edges

    edge_C=cell2mat(all_coords(k:num_edges:end,[4 6 7 8 9]));
    
    edge_C(:,5)=edge_C(:,4)-1;

    pos=find(edge_C(:,4)==78);
    edge_C(pos,5)=86;

    for i=edge_C(pos+1,1):edge_C(end,1)
    edge_C(i,5)=edge_C(i-1,5)+20;
    end

    pos=find(edge_C(:,4)==118);
    edge_C(pos,5)=486;

    for i=edge_C(pos+1,1):edge_C(end,1)
    edge_C(i,5)=edge_C(i-1,5)+20;
    end

    subplot(num_edges/4,4,k)
    plot(strain_interest(1:27,4),movmean(edge_C(1:27,5),5),'->','LineWidth',2,'MarkerSize',2,'Color',[edge_C(1,3)./max_angle 0 1-edge_C(1,3)./max_angle]);
    hold all
    plot(strain_interest(27:end,4),movmean(edge_C(27:end,5),5),'-<','LineWidth',2,'MarkerSize',2,'Color',[0.8 0.8 0.8]);
    hold all
    ylim([0 70]);
    xlim([0 0.8]);
    xticks([0 0.4 0.8]);
    title(strcat(int2str(k), ' , ', sprintf('%0.1f')) )
    set(gca,'FontSize',14,'LineWidth',1.2,'TickLength',[0.05 0.05]);
    % legendEntries{k} = [sprintf('%0.2f',edge_C(1,3))];
% pause

end





%% initial and at different strains

initial_tilt_angle=all_coords(1:20,[3 4 7 8 9]);
bending_data_final=all_coords(141:160,[3 4 6 7 8 9]);
bending_data_initial=all_coords(1:20,[3 4 6 7 8 9]);
%
figure
plot(abs([initial_tilt_angle{:,3}]),[bending_data_final{:,3}],'o' );
yyaxis right
plot(abs([initial_tilt_angle{:,3}]),([bending_data_final{:,4}]).^2,'s' );



%%


% Sort edges by initial angle

total_bending_comp=cell2mat(all_coords(:,4:6));
[sorted_angles, idx] = sort(total_bending_comp(1:20:end,3));
sorted_bending = total_bending_comp(idx, :);

time=1:41;
figure;
imagesc(time, 1:20, sorted_bending);
colormap(parula);
colorbar;
xlabel('Time');
ylabel('Edges (sorted by initial angle)');
title('Edge Bending Over Time Sorted by Initial Tangent Angle');
