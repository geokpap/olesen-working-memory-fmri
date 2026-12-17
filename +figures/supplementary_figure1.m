function fig = supplementary_figure1(countsPath, outputDir)
% Recreate the paired WM5 sensitivity plot from exact-sequence counts.
opts = detectImportOptions(countsPath,'FileType','text','Delimiter','\t');
opts = setvartype(opts,{'subject','group','condition','window'},'string');
t = readtable(countsPath,opts);
t = t(t.window=="MB12" & t.condition=="WM5",:);
assert(all(t.n>0) && all(t.correct>=0 & t.correct<=t.n),'Invalid exact-sequence counts.');
fig = figure('Color','white','Position',[100 100 720 450]);
ax = axes(fig);
hold(ax,'on');
groups = ["ALL","MB"];
colours = [0.13 0.34 0.47; 0.34 0.34 0.34];
expected = [17,21];
% Two-sided t(.975,16) and t(.975,20); these fixed cohorts need no toolbox.
critical = [2.11990529922101,2.08596344726586];
for g = 1:2
    a = sortrows(t(t.group==groups(g) & t.visit==1,:), 'subject');
    b = sortrows(t(t.group==groups(g) & t.visit==2,:), 'subject');
    n = height(a);
    assert(n==expected(g) && numel(unique(a.subject))==n && isequal(a.subject,b.subject),'Invalid paired cohort.');
    y = 100*[a.correct./a.n, b.correct./b.n];
    x = [1 2]+3*(g-1);
    plot(ax,x,y','-o','Color',0.72+0.28*colours(g,:),'MarkerSize',2);
    errorbar(ax,x,mean(y,1),critical(g)*std(y,0,1)/sqrt(n),'-o','LineWidth',2, ...
        'Color',colours(g,:),'MarkerFaceColor',colours(g,:),'CapSize',8);
end
xticks(ax,[1 2 4 5]);
xticklabels(ax,{'ALL earlier','ALL later','MB earlier','MB later'});
ylabel(ax,'WM5 exact sequence accuracy (%)');
ylim(ax,[-3 103]);
yticks(ax,0:25:100);
box(ax,'off');
if ~isfolder(outputDir), mkdir(outputDir); end
exportgraphics(fig,fullfile(outputDir,'Supplementary_Figure_1.pdf'),'ContentType','vector');
end
