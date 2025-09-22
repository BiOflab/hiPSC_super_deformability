
st=1;
tic
thickness=[];

f=figure;
set(findall(gcf,'-property','FontSize'),'FontSize',20)
set(gcf,'units','points','OuterPosition',[500,120,650,650]);

for fr=fr_start:frame_interval:fr_end
        
    Vf=read(Vid,fr);
    V=squeeze(Vf(:,:,1));
    
    % n=fr;
    % radius=0;
    % postion=[];

    store_rot=1;

    for rot=rot_start:rot_interval:rot_end

        % pause();
    
        Im=V;
        Im=imrotate(Im,rot,'crop');
        
        BWs=read(Vid_Mask,fr);
        BWs=squeeze(BWs(:,:,1));
        BWs(1:end,pipette_position:end)=0;
        
        BWs=imrotate(BWs,rot,'crop');
        BWs=bwareafilt(logical(BWs),1);
    
        % BWs=imclearborder(BWs);
    
        % se90 = strel('line',16,90);
        % se0 = strel('line',16,0);
        % BWsdil = imdilate(BWs,[se90 se0]);
    
        % BWdfill = imfill(BWsdil,'holes');
        % BW_filt=bwareafilt(logical(BWdfill),1);
        
        switch erode_case

        case 1
        se_erode1=strel('line',erode_factor,0);
        se_erode2=strel('line',erode_factor,90);
        BWs=imerode(BWs,[se_erode1 se_erode2]);
        
        end
        
        BW_filt=bwareafilt(logical(BWs),1);
        ROI = regionprops(BW_filt,'Centroid','Area','BoundingBox','MajorAxisLength','MinorAxisLength','Image','Circularity','PixelList');
       
        % BW_filt=circshift(BW_filt,[0,0]);
        % BW_filt=imrotate(BW_filt,rot,'crop');
    
        % subplot(1,1,1)
        % im_mask=labeloverlay(Im,BW_filt,'Transparency',0.75);
        % imshow(im_mask);
        % title(int2str(fr));
        % pause
        % break
        % 
        Im_final=zeros( size(Im,1) , size(Im,2));
        for i=1: size(ROI.PixelList,1)
        
            Im_final(ROI.PixelList(i,2),ROI.PixelList(i,1))=Im(ROI.PixelList(i,2),ROI.PixelList(i,1));
        
        end
        
        win_size_x=ROI.BoundingBox(3)/2;
        V_quad= Im_final ( floor(ROI.Centroid(2)-win_size_y) : floor(ROI.Centroid(2)+win_size_y) , ...
                           floor(ROI.Centroid(1)): floor(ROI.Centroid(1)+win_size_x)     );
        
    
        %%%% check ROI
        %______________________________________________________________________
        % subplot(1,1,1)
        % imshow(uint8(Im_final*plot_intensity_scale));
        % rectangle("Position",[floor(ROI.Centroid(1)), floor(ROI.Centroid(2)-win_size_y), win_size_x, 2*win_size_y],'EdgeColor','y');
        % pause
        % break
    
        V_quad=imgaussfilt(V_quad, gauss_STD);
        profile=(mean(V_quad,1)).^intensity_gamma;
    
        
        
        grad_prof=abs(gradient((profile))');

        [Maxima,MaxIdx]=islocalmax(grad_prof,'MinProminence',prominence);
        max_pos=Maxima.*grad_prof;
        
        %%%% check plots
        %_____________________________________________________________________
        % subplot(2,1,1)
        % plot(movmean(profile,1));
        % % hold on
        % % plot(min_pos,'s');
        % 
        % hold off
        % pause

        if grad_check==true
            
            subplot(2,1,1)
            imshow(uint8(V_quad*plot_intensity_scale));
            colormap parula
            subplot(2,1,2)
            plot(grad_prof);
            hold on
            plot(max_pos,'s');
            xlim([0 size(grad_prof,1)]);
            ylim([0 max(grad_prof)]);
            hold on
            line([0 size(grad_prof,1)],[ threshold_lumen_gradient   threshold_lumen_gradient ],'Color','r');
            hold on
            line([threshold_lumen_pos_interior threshold_lumen_pos_interior],[ 0   max(grad_prof) ],'Color','b');
            pause;
            break

        end
        % title('Frame',int2str(fr));
        % break
          
        %%%___outer edge detection___
        %___________________________________________________________
        for i=size(profile,2):-1:1
          
            if  profile(1,i) > 0
                store_edge_pos=[i profile(1,i)];
                break
            end
        
        end
    
        %%%%%%___ lumen edge detection____
    
        %%% 1. Intensity gradients
        %___________________________________________________________
        switch analysis_method
        case 1

            store=0;
    
            for s= threshold_lumen_pos_interior:store_edge_pos(1,1)-threshold_thickness
    
                if  grad_prof(s) > threshold_lumen_gradient
                     store_min=[s profile(1,s)];
                     store=store+1;
                     break
                end
    
            end
        
        %%% 2. Minima thresholding 
        %_________________________________________________________________
        case 2
            
            store=0;
            for s=store_edge_pos(1,1)-threshold_thickness:-1:1    
               if grad_prof(s) > threshold_lumen_gradient
    
                   store_min=[s profile(1,s)];
                   store=store+1;   
    
                   break        
               end
               % if profile(1,s)<lim_intensity
               %      store_min=[s profile(1,s)];
               %      store=store+1;   
               %      break
               % end
            end

            

        %%% 3. Minimum absolute intensities
        %_________________________________________________________________ 
        case 3

            store=0;
            for s=store_edge_pos(1,1)-threshold_thickness:-1:1    
             if profile(1,s)<lim_intensity
                    store_min_temp(2,:)=[s profile(1,s)];
                    store=store+1;   
                    break
             end
            end
    
            [min_abs_val,min_abs_idx]=min(store_min(:,2));
    
            store_min=store_min_temp(min_abs_idx,:);
      
      
        

        %%% 4. Maxima above threshold
        %_________________________________________________________________
        case 4
            
            store=0;
            for s=store_edge_pos(1,1)-threshold_thickness:-1:threshold_lumen_pos_interior  
                [val_max, ind_max]=max(max_pos);

                store_min=[s profile(1,s)];
               if max_pos(s) > threshold_lumen_gradient
    
                   store_min=[s profile(1,s)];
                   store=store+1;   
    
                   break        
               end
               % if profile(1,s)<lim_intensity
               %      store_min=[s profile(1,s)];
               %      store=store+1;   
               %      break
               % end
            end

        %%% 5. Maxima 
        %_________________________________________________________________
         case 5
            
            store=0;

            [val_max, ind_max]=max(max_pos(threshold_lumen_pos_interior:store_edge_pos(1,1)-threshold_thickness,1));

            store_min=[ind_max+threshold_lumen_pos_interior-1 profile(1,ind_max+threshold_lumen_pos_interior-1)];

            store=store+1; 
            
        end

        V_rot0=[size(Im_final,2)/2 ; size(Im_final,1)/2];

        thickness(st,:)=[rot fr abs( store_min(1,1)-store_edge_pos(1,1) ) store_edge_pos(1,1) (ROI.MajorAxisLength+ROI.MinorAxisLength)/2 store ROI.Centroid(1) ROI.Centroid(2)]; 
      
        st=st+1;
        
        %%%% plot section
        %____________________________________________________________________________________________________
        
        % subplot(2,1,1)
        % imshow(uint8(Im_final));
        % rectangle("Position",[floor(ROI.Centroid(1)), floor(ROI.Centroid(2)-win_size_y), win_size_x, 2*win_size_y],'EdgeColor','y');
        % hold on
        % if store ==0
        % line([ store_min(:,1)+floor(ROI.Centroid(1))   store_edge_pos(1)+floor(ROI.Centroid(1)) ],[size(V_quad,1)/2+floor(ROI.Centroid(2)-win_size_y)   size(V_quad,1)/2+floor(ROI.Centroid(2)-win_size_y)],'Color','r')
        % else
        % line([ store_min(:,1)+floor(ROI.Centroid(1))   store_edge_pos(1)+floor(ROI.Centroid(1)) ],[size(V_quad,1)/2+floor(ROI.Centroid(2)-win_size_y)   size(V_quad,1)/2+floor(ROI.Centroid(2)-win_size_y)],'Color','g')
        % end
         % rectangle("Position",[ROI.BoundingBox(1), ROI.BoundingBox(2), ROI.BoundingBox(3), ROI.BoundingBox(4)],'EdgeColor','y');
        % hold on
        % plot(floor(ROI.Centroid(1)),floor(ROI.Centroid(2)),'s');
              
        % position_lumen(fr,st,:)=[vect_rot_1(1,1)+V_rot0(1,1) , vect_rot_1(2,1)+V_rot0(2,1)];
        % position_outer(fr,st,:)=[vect_rot_2(1,1)+V_rot0(1,1) , vect_rot_2(2,1)+V_rot0(2,1)];
    
        if plot_flag==true

            vect_xy_1=[ store_min(:,1)+floor(ROI.Centroid(1))    ; 
                  size(V_quad,1)/2+floor(ROI.Centroid(2)-win_size_y) ]-V_rot0;
        
            vect_xy_2=[ store_edge_pos(1)+floor(ROI.Centroid(1))    ; 
                  size(V_quad,1)/2+floor(ROI.Centroid(2)-win_size_y) ] -V_rot0;
        
            vect_cent_1=[ floor(ROI.Centroid(1))    ; 
                  size(V_quad,1)/2+floor(ROI.Centroid(2)-win_size_y) ] -V_rot0 ;

            vect_rot_1 = [cos(rot*pi/180) -sin(rot*pi/180) ; sin(rot*pi/180) cos(rot*pi/180)]*vect_xy_1;
            vect_rot_2 = [cos(rot*pi/180) -sin(rot*pi/180) ; sin(rot*pi/180) cos(rot*pi/180)]*vect_xy_2;
            vect_centroid=[cos(rot*pi/180) -sin(rot*pi/180) ; sin(rot*pi/180) cos(rot*pi/180)]*vect_cent_1;
    
            subplot(1,2,1)


            plot(grad_prof);
            hold on
            plot(max_pos,'s');
            hold on
            plot(store_min(:,1),grad_prof(store_min(:,1)),'*');
            hold on
            % plot(profile);
            % grid on
            ylim([0,ylim_grad_plot]);
            xlim([0,size(grad_prof,1)]);
            hold on
            line([threshold_lumen_pos_interior, threshold_lumen_pos_interior],[0,ylim_grad_plot]);
            hold on
            line([0, size(profile,2)],[threshold_lumen_gradient,threshold_lumen_gradient]);
            hold on
            pause(0.00000000000001);
            title(int2str(rot));
            hold off

    
            subplot(1,2,2)       
            if rot==rot_start
                imshow(uint8(V*plot_intensity_scale));
                hold on
            end
                               
            if store==0

                color_plot='k';
                % line([ vect_rot_1(1,1)+V_rot0(1,1)   vect_rot_2(1,1)+V_rot0(1,1) ],[ vect_rot_1(2,1)+V_rot0(2,1)    vect_rot_2(2,1)+V_rot0(2,1)  ],'Color','r');
                % plot(vect_rot_1(1,1)+V_rot0(1,1),vect_rot_1(2,1)+V_rot0(2,1),'o');
                % [vect_rot_1(1,1)+V_rot0(1,1),vect_rot_1(2,1)+V_rot0(2,1)]
                % hold on
            else
                color_plot=[26 229 197]/255;
                % line([ vect_rot_1(1,1)+V_rot0(1,1)   vect_rot_2(1,1)+V_rot0(1,1) ],[ vect_rot_1(2,1)+V_rot0(2,1)    vect_rot_2(2,1)+V_rot0(2,1)  ],'Color','g'); 
                % plot(vect_rot_1(1,1)+V_rot0(1,1),vect_rot_1(2,1)+V_rot0(2,1),'o');
                % hold on
            end

            line([ vect_rot_1(1,1)+V_rot0(1,1)   vect_rot_2(1,1)+V_rot0(1,1) ],[ vect_rot_1(2,1)+V_rot0(2,1)    vect_rot_2(2,1)+V_rot0(2,1)  ],'Color',color_plot);
            hold on

            % store_points_lumen(rot,:)=[rot vect_rot_1(1,1)+V_rot0(1,1)  vect_rot_1(2,1)+V_rot0(2,1) ];

            % store_points_lumen(rot,:)=[rot vect_rot_1(1,1)+V_rot0(1,1)  vect_rot_1(2,1)+V_rot0(2,1) ];

            % plot(vect_centroid(1,1)+V_rot0(1,1),vect_centroid(2,1)+V_rot0(2,1),'+','MarkerFaceColor','r','MarkerSize',4);
            


            center(store_rot,:)=[vect_centroid(1,1)+V_rot0(1,1) vect_centroid(2,1)+V_rot0(2,1)];
            
            % radius_out(store_rot) = sqrt(  (vect_rot_2(1,1) - vect_centroid(1,1)).^2 + (vect_rot_2(2,1) - vect_centroid(2,1)).^2 );
            % radius_in(store_rot) = sqrt(  (vect_rot_1(1,1) - vect_centroid(1,1)).^2 + (vect_rot_1(2,1) - vect_centroid(2,1)).^2 );
            % 
            title(strcat(int2str(fr)));

            switch pause_case
            case 1
            pause(pause_time_rot)
            case 2
            pause  
            end
            
        end


        store_rot=store_rot+1;
        
    end
   

    % radius_out_mean=mean(radius_out(1:end));
    % radius_in_mean=mean(radius_in(1:end));
    % 
    center_mean=median(center(1:end,:),1);
    % 
    % theta=linspace(0,2*pi,100);
    % 
    % xL_c=center_mean(1)+radius_in_mean*cos(theta);
    % yL_c=center_mean(2)+radius_in_mean*sin(theta);
    % 
    % xS_c=center_mean(1)+radius_out_mean*cos(theta);
    % yS_c=center_mean(2)+radius_out_mean*sin(theta);
    % 
    % plot(xL_c,yL_c,'-','Color','b','LineWidth',1);
    % hold on
    % plot(xS_c,yS_c,'-','Color','b','LineWidth',1);
    % hold on

    plot(center_mean(1),center_mean(2),'+','LineWidth',1.5,'Color','w');
    
    % 
    % xL=store_points_lumen(:,2);
    % xL=xL(xL~=0);
    % yL=store_points_lumen(:,3);
    % yL=yL(yL~=0);
    % 
    % lumen_ch=convhull(xL,yL);
    % plot(xL(lumen_ch),yL(lumen_ch),'-','Color','g');

    % pause

    % radius_out=[];
    % radius_in=[];
    % center=[];

    if flag_save==true

        exportgraphics(gcf,strcat(folder_save,'\frame_',num2str(fr),'.tif'),'Resolution',300);
        % savefig(strcat(folder_save,'\frame_',num2str(fr)));
    
        % close all

    end

end

toc

