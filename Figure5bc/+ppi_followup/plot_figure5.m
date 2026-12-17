function fig=plot_figure5(components,slopes,output)
% Recreate Figure 5 from both aggregate TSVs, with no private fit tree.
[~,~,ext]=fileparts(output);
if strcmpi(ext,'.svg')
    figure5Vector(components,slopes,output);fig=[];return
end
assert(any(strcmpi(ext,{'.pdf','.png'})),'Expected SVG, PDF or PNG output.');
[means,estimates]=figure5Data(components,slopes);T=targets();
fig=figure('Color','white','Position',[100 100 1050 860],'Visible','off');
names=["Hippocampus","PCC","PCC"]; locations=["Occipital","Right frontal","Medial frontal"];
styles={'-','--',':'};markers={'o','^','s'}; colors=[0 .42 .60;.62 .32 .01;.34 .41 .47];
handles=gobjects(1,3);
for j=1:3
    for i=1:2
        groups=["ALL","MB"]; n=[17 22];group=groups(i);
        ax=axes(fig,'Position',[.15+(j-1)*.282,.65-(i-1)*.224,.245,.155]);hold(ax,'on');
        yline(ax,0,'Color',[.61 .67 .72],'HandleVisibility','off');
        for c=1:3
            h=plot(ax,[1 2],reshape(means(j,i,c,:),1,2), ...
                'Color',colors(c,:),'LineStyle',styles{c},'Marker',markers{c},'MarkerFaceColor',colors(c,:), ...
                'MarkerEdgeColor','white','LineWidth',1.9);
            if i==1 && j==1,handles(c)=h;end
        end
        xlim(ax,[.84 2.16]);ylim(ax,[-34 15]);xticks(ax,[1 2]);xticklabels(ax,{'Earlier','Later'});
        yticks(ax,-30:10:10);ax.YGrid='on';ax.XColor=[.25 .3 .32];ax.Box='off';ax.TickLength=[0 0];
        if j>1,yticklabels(ax,{});end
        if j==1,ylabel(ax,sprintf('%s\nn = %d',group,n(i)));end
        if i==1
            comparator="Control";if T.contrast(j)==13,comparator="WM3";end
            title(ax,{char(names(j)+" seed"),char(locations(j)+" cluster"),char("WM5 – "+comparator+" recall")},'FontSize',10);
        end
    end
end
L=legend(handles,{'WM5','WM3','Control'},'Orientation','horizontal','Box','off');
L.Units='normalized';L.Position=[.07 .918 .34 .042];
annotation(fig,'textbox',[.017 .957 .94 .04],'String','A     Condition-specific recall coupling across visits', ...
    'EdgeColor','none','FontSize',14,'FontWeight','bold');
annotation(fig,'textbox',[.015 .368 .95 .035],'String','PPI coefficient in native units', ...
    'EdgeColor','none','FontSize',10);
annotation(fig,'line',[.02 .98],[.351 .351],'Color',[.8 .84 .86]);
annotation(fig,'textbox',[.017 .302 .95 .041],'String','B     Association with individual WM5 accuracy gain', ...
    'EdgeColor','none','FontSize',14,'FontWeight','bold');
ax=axes(fig,'Position',[.33 .1 .40 .15]);hold(ax,'on');
xline(ax,0,'--','Color',[.55 .62 .68]);ylim(ax,[.5 3.5]);xlim(ax,[-3.7 3.7]);
yticks(ax,[]);xticks(ax,-3:3);xlabel(ax,'Accuracy gain (percentage points) per 10-unit decrease in WM5 PPI');
annotation(fig,'textbox',[.78 .258 .18 .04],'String','Slope [95% CI]','HorizontalAlignment','right','EdgeColor','none');
for j=1:3
    pos=4-j;b=estimates(j,1);lo=estimates(j,2);hi=estimates(j,3);
    plot(ax,[lo hi],[pos pos],'-','Color',colors(1,:),'LineWidth',1.5);
    plot(ax,[lo hi],[pos pos],'|','Color',colors(1,:),'MarkerSize',7);
    plot(ax,b,pos,'o','Color',colors(1,:),'MarkerFaceColor',colors(1,:));
    yy=.1+(pos-.5)/3*.15-.016;
    annotation(fig,'textbox',[.055 yy .26 .035],'String',char(names(j)+" · "+lower(locations(j))), ...
        'EdgeColor','none','VerticalAlignment','middle');
    annotation(fig,'textbox',[.735 yy .225 .035],'String',sprintf('%.2f [%.2f, %.2f]',b,lo,hi), ...
        'EdgeColor','none','HorizontalAlignment','right','VerticalAlignment','middle');
end
folder=fileparts(output);if ~isempty(folder) && ~isfolder(folder),mkdir(folder);end
if strcmpi(ext,'.png'),exportgraphics(fig,output,'Resolution',300);
else,exportgraphics(fig,output,'ContentType','vector');end
end
