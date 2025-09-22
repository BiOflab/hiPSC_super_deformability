

file_name="probability_distribution_bending energy.fig";
open(file_name);


% brush('on');
% b.Color = 'green';


%
%
h = gcf; %current figure handle
% set(findall(gcf,'-property','FontSize'),'FontSize',40)
% set(gcf,'units','points','position',[411.5,105,680,600.5]);


axesObjs = get(h, 'Children');  %axes handles
dataObjs = get(axesObjs, 'Children'); %handles t

set(findall(gcf,'-property','FontSize'),'FontSize',50);
axes1=gca;

lines = findall(gcf, 'Type', 'Line');

for i=1:size(lines,1)
lines(i,1).MarkerSize = 16;
lines(i,1).LineWidth = 4;
% lines(i,1).MarkerFaceColor=lines(i,1).MarkerEdgeColor;
% lines(i,1).Color='b';
end


% set(gca,'')
set(gcf,'units','points','position',[556.5,61.5,743.25,645]);

%%% fix aspect ratio
% set(axes1,  'FontSize',50,'LineWidth',5,'PlotBoxAspectRatio',...
%     [1.05278592375367 1 1],'TickDir','out','TickLabelInterpreter','none',...
%     'TickLength',[0.04 0.025],'OuterPosition',[0.1,0.1,0.86,0.93],...
%     'InnerPosition',[0.22,0.23,0.67,0.73],'box','off');

set(axes1,  'FontSize',50,'LineWidth',5,'TickDir','out','TickLabelInterpreter','none',...
    'TickLength',[0.04 0.025],'OuterPosition',[0.1,0.1,0.86,0.93],...
    'InnerPosition',[0.22,0.23,0.67,0.73],'box','off');

xl = get(axes1, 'XLabel'); % Get XLabel handle
set(xl,'Units','normalized','Position', [0.5,-0.17,0],'FontSize',50); % Adjust position
y1 = get(axes1, 'YLabel'); % Get XLabel handle
set(y1, 'Units','normalized', 'Position', [-0.19,0.5,0],'FontSize',50); % Adjust position

% xlim([0,4]);


%%
exportgraphics(gcf, strcat(file_name,'.emf'), 'ContentType', 'vector');

