%% plot parameters 

ax_title=[{'Time (s)'},{'Thickness (µm)'},{'err'}, {'Outer Radius (µm)'}, {'err'}, {'Lumen Radius (µm)'}, {'err'},...
          {'Lumen Volume (nL)'},{'err'}, {'Cyst cellular volume (nL)'}];

% a=t_thick(end,6)/t_thick(2,6);
% E=2.5*t_thick(1,6)/t_thick(1,2)*(a^3/a-1);

switch error_bar_area
    case 1

    y_high=(y_plot)+y_err1;
    y_low=(y_plot)-y_err1;

    if fig_case==true
        figure
    end
    
    area((x_plot), movmean(y_high,movmean_sample)*plot_factor, 'EdgeColor','none','FaceColor',[0.9 0.9 0.9]);
    hold on
    area((x_plot), movmean(y_low,movmean_sample)*plot_factor,'EdgeColor','none','FaceColor',[1 1 1]);
    hold on
    
    % e1=errorbar(x_plot, y_plot,  y_err1, 'vertical','-','MarkerFaceColor','b','MarkerSize',8);
    % e1.CapSize=0;
        
    e1=plot(x_plot,  y_plot*plot_factor, 'o','MarkerFaceColor','b'  ,'MarkerFaceColor','k', 'MarkerSize',6,'LineWidth',3,'Color','k');
    hold on
    
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    ylim([min(y_low*plot_factor)  max(y_high*plot_factor)]);

    case 2
    if fig_case==true
        figure
    end
    e1=errorbar(x_plot, y_plot*plot_factor,  y_err1*plot_factor, 'vertical','-','MarkerFaceColor','b','MarkerSize',8);
    e1.CapSize=0;
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    ylim([min( (y_plot-y_err1)*plot_factor )   max((y_plot+y_err1)*plot_factor)]);
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));

    case 3
    if fig_case==true
        figure
    end
    shadedErrorBar(x_plot,movmean(y_plot./y_plot(1),movmean_sample)*plot_factor,movmean(y_err1./y_plot(1),movmean_sample)*plot_factor,'lineprops','-b','patchSaturation',0.33);
    % e1=errorbar(x_plot, y_plot./y_plot(1),  y_err1./y_plot(1), 'vertical','-','MarkerFaceColor','b','MarkerSize',8,'LineWidth',1,'Color',[0.1 0.1 0.1]);
    % e1.CapSize=0;
    hold on
    % plot(x_plot, y_plot./y_plot(1), '-o','MarkerFaceColor','b'  ,'MarkerFaceColor','k', 'MarkerSize',6,'LineWidth',3,'Color','k');
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    ylim([min( (y_plot-y_err1)./y_plot(1)*plot_factor )   max((y_plot+y_err1)./y_plot(1)*plot_factor)]);
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));

    case 4
    if fig_case==true
        figure
    end
    shadedErrorBar(x_plot,movmean(y_plot,movmean_sample)*plot_factor,movmean(y_err1,movmean_sample)*plot_factor,'lineprops',{'o','MarkerFaceColor','b'},'patchSaturation',0.20);
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    % ylim([min((y_plot-y_err1)*plot_factor)  max((y_plot+y_err1)*plot_factor)]);
    % xlim([min(x_plot)  max(x_plot)]);
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));
    box on

    case 5
    if fig_case==true
        figure
    end
    plot(x_plot,movmean(y_plot,movmean_sample)*plot_factor,'-o','MarkerFaceColor',[0.8 0.8 0.8],'MarkerSize',8,'LineWidth',1,'Color',[0.1 0.1 0.1]);
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    % ylim([min((y_plot-y_err1)*plot_factor)  max((y_plot+y_err1)*plot_factor)]);
    box on   
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));

    case 6
    if fig_case==true
        figure
    end
    plot(x_plot-x_plot(1),movmean(y_plot,movmean_sample)*plot_factor,'-','MarkerFaceColor',[0.8 0.8 0.8],'MarkerSize',8,'LineWidth',3,'Color',[0.1 0.1 0.1]);
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    ylim([min((y_plot)*plot_factor)  max((y_plot)*plot_factor)]);
    box on   
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));

    case 7
    if fig_case==true
        figure
    end
    shadedErrorBar(x_plot-x_plot(1),movmean(y_plot,movmean_sample)*plot_factor,movmean(y_err1,movmean_sample)*plot_factor,'lineprops','-o','patchSaturation',0.33);
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    % ylim([min( (y_plot-y_err1)./y_plot(1)*plot_factor )   max((y_plot+y_err1)./y_plot(1)*plot_factor)]);
    box on   
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));

    case 8
    if fig_case==true
        figure
    end
    shadedErrorBar(x_plot-x_plot(1),movmean(y_plot./y_plot(1),movmean_sample,"Endpoints","discard")*plot_factor,movmean(y_err1./y_plot(1),movmean_sample)*plot_factor,'lineprops','-b','patchSaturation',0.33);
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    % ylim([min( (y_plot-y_err1)./y_plot(1)*plot_factor )   max((y_plot+y_err1)./y_plot(1)*plot_factor)]);
    box on   
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));
    
    case 9
    if fig_case==true
        figure
    end
    plot(x_plot-x_plot(1),movmean(y_plot./y_plot(1),movmean_sample)*plot_factor,'-','MarkerFaceColor',[0.8 0.8 0.8],'MarkerSize',8,'LineWidth',3,'Color',[0.1 0.1 0.1]);
    set(findall(gcf,'-property','FontSize'),'FontSize',40)
    set(gcf,'units','points','OuterPosition',[800,120,650,650]);
    ylim([min((y_plot)*plot_factor)  max((y_plot)*plot_factor)]);
    box on   
    xlabel(ax_title(x_data));
    ylabel(ax_title(y_data));
    

end

set(findall(gcf,'-property','FontSize'),'FontSize',50)
set(gcf,'units','points','OuterPosition',[800,120,650,650]);
set(gca,'linewidth',2);
set(gca,'TickLength',[0.02 , 0.025]);
hold all