%% calculate properties about the thickness

st=1;
t_thick=[];
t_store=[];

frame=fr_start;

while frame <= fr_end
  
    [val,index]=find(thickness(:,2)==frame);
    
    t_store=thickness(val(1):val(end),:);
    out=t_store;   %%% column 3 is thickness and column 4 is outer radius
    
    % radius_outer_inner(st,:)=[i (sum( t_store(:,4).^2./2*rot_interval*pi/180,'all')/pi)^0.5  (sum((t_store(:,4)-t_store(:,3)).^2./2*rot_interval*pi/180,'all')/pi)^0.5];
    % out = t_store(all(t_store,2),:);
    % r(st,:)=[i max(out(:,4)-out(:,3)) min(out(:,4)-out(:,3))];
    
    layer_thickness=out(:,3);
    lumen_radius=out(:,4)-out(:,3);
    
    cell_layer_volume=4/3*pi* ( out(:,4).^3 - ( out(:,4) - out(:,3) ).^3 );
    lumen_volume= 4/3*pi*( out(:,4) - out(:,3) ).^3;
    
    % t_thick(st,:)= [i mean(out(:,3)) std(out(:,3))  mean(out(:,4))  std(out(:,4)) mean(out(:,4))-mean(out(:,3)) std(out(:,4)-out(:,3)) ...
    %                 4/3*pi* ( mean(out(:,4)) - mean(out(:,3)) ).^3   std(4/3*pi* (out(:,4)-out(:,3)).^3) ...
    %                 mean( 4/3*pi* ( out(:,4).^3 - ( out(:,4) - (out(:,3) ).^3 )))  std ( 4/3*pi* ( out(:,4).^3 - ( out(:,4) - out(:,3) ).^3) )];
    % R(st,:)=[i max(out(:,4)) min(out(:,4))];
    
    % t_thick(st,:)=[i mean(out(:,3)) std(out(:,3))  mean(out(:,4))  std(out(:,4)) mean(out(:,4))-mean(out(:,3)) std(out(:,4)-out(:,3)) ...
    %                 4/3*pi* ( mean(out(:,4)) - mean(out(:,3)) ).^3   std(4/3*pi* (out(:,4)-out(:,3)).^3) ...
    %                 4/3*pi* ( mean(out(:,4)).^3 - ( mean(out(:,4)) - mean(out(:,3)) ).^3 )   4/3*pi* ( std(out(:,4)).^3 - (std(out(:,4)) - std(out(:,3))).^3)];
    
    t_thick(st,:)=[frame mean(layer_thickness) std(layer_thickness)  mean(out(:,4))  std(out(:,4)) mean(lumen_radius) std(lumen_radius) ...
                     mean(lumen_volume)    std(lumen_volume)     mean(cell_layer_volume)   std(cell_layer_volume) ];
    
    %%%% column 2 is thickness,|| column 4 is outer radius || column 6 is inner
    %%%% radius || column 8 is lumen volume || column 10 is cyst cellular volume.
    
    st=st+1;
    frame=frame+frame_interval;

end


