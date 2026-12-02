function [fig, stats] = plot_figure3(inputPath, outputDir)
%PLOT_FIGURE3 Draw manuscript Figure 3a–c from the private paired-accuracy MAT file.
%   [fig,stats] = plot_figure3(privateMat) displays the three panels.
%   [fig,stats] = plot_figure3(privateMat, outputDir) also exports the figure.
%   The input is MB_paired_accuracy_inputs.mat or a file created by the
%   original repository's figures.prepare_figure3 from private visit and pair ledgers.
%   Keep participant-level inputs and figure exports outside the repository.
%
%   A: Four folder-specific paired samples. Four COGTRN patients contribute
%      the same pre/post observations to the 1-2 and 3-4 comparisons.
%   B: Patients with all five confirmed clinical visits.
%   C: First three distinct testing dates for each patient with at least
%      three visits, including the four in B. Ordinal visits may have
%      different clinical day numbers; four first visits are unnumbered.
%
%   MAT inputs are documented by sessionColumns, pairColumns and dataSource.
%   sessions contains one row per patient/date contributing to the figure.
%   Scores use complete, correct ordered sequences in the two standard runs.
%   bootRows contains the original 50,000 patient resamples per pair, so the
%   pointwise bootstrap intervals reproduce the reference without RNG variation.

if nargin < 2
    outputDir = '';
end
assert(isfile(inputPath), 'A private figure input MAT file is required.');
S = load(inputPath);
session = S.sessions;
pair = double(S.pairs);
conditions = S.conditions(:);
assert(isequal(conditions, {'Control';'WM3';'WM5'}), 'Unexpected condition order.');
assert(isequal(size(session),[122 9]) && size(unique(session(:,1:2),'rows'),1)==122, ...
    'Expected one row per contributing patient and testing date.');
assert(isequal(size(pair),[78 3]) && all(ismember(pair(:,1),1:4)), 'Unexpected pair roster.');
assert(all(all(pair(:,2:3)>=1 & pair(:,2:3)<=size(session,1))), 'Invalid pair index.');
correct = session(:,4:6);
trials = session(:,7:9);
assert(all(all(trials==repmat([12 6 6],size(trials,1),1))) && ...
    all(correct(:)>=0 & correct(:)<=trials(:) & correct(:)==round(correct(:))), ...
    'Unexpected trial counts in this fixed dataset.');
accuracy = 100 .* correct ./ trials;
assert(all(session(pair(:,2),1)==session(pair(:,3),1)) && ...
    all(session(pair(:,2),2)<session(pair(:,3),2)), 'Check patient/date pairing.');
stats = pairedStatistics(pair, session(:,1), correct, accuracy, conditions, S);
[five, three] = trajectoryRows(session(:,1:3));
assert(size(five,1)==4 && size(three,1)==21, ...
    'Longitudinal cohorts differ from the reference.');
assert(all(ismember(five(:,1:3),three,'rows')) && sum(isnan(session(three(:,1),3)))==4, ...
    'The first-three-visit selection differs from the reference.');

% Appearance. All coordinates below are normalized to this page size.
style.font = 'Arial';
if any(strcmpi(listfonts,'DejaVu Sans'))
    style.font = 'DejaVu Sans';
end
style.ink    = [25 49 70]/255;
style.sub    = [69 93 109]/255;
style.grid   = [220 229 235]/255;
style.blue   = [25 103 157]/255;
style.dark   = [18 74 115]/255;
style.dot    = [53 122 171]/255;
style.face   = [234 242 247; 177 205 223]/255;
style.light  = [189 204 216]/255;
style.five   = [23 102 155; 7 136 120; 182 105 35; 118 83 148]/255;
style.marker = {'o','s','^','d'};
pageSize = [15.1 11.65];
fig = figure('Name','Paired accuracy across MB visits','NumberTitle','off', ...
    'WindowStyle','normal','Color','white','Units','inches','Position',[.2 .35 pageSize], ...
    'PaperUnits','inches','PaperSize',pageSize,'PaperPosition',[0 0 pageSize], ...
    'PaperPositionMode','manual','InvertHardcopy','off');

left = .083; right = .973; gap = .050; width = (right-left-2*gap)/3;
col = left+(0:2)*(width+gap);
% A page-coordinate axes keeps captions and keys aligned in vector exports.
page = axes('Parent',fig,'Units','normalized','Position',[0 0 1 1], ...
    'XLim',[0 1],'YLim',[0 1],'Visible','off','HandleVisibility','off');
hold(page,'on');
pageText(page,left,.968,'MB   /   OLESEN WORKING MEMORY',9.3,'bold',style.blue,style.font);
pageText(page,right,.968,'BEHAVIORAL ACCURACY     /     01',9.1,'bold',style.sub,style.font,'right');
pageText(page,left,.929,'Paired accuracy across MB visits',25.5,'bold',style.ink,style.font);
pageText(page,left,.896, ...
    'Each line connects scores from the same patient. Bars summarize the patients available for that visit pair.', ...
    12.1,'normal',style.sub,style.font);
for h = [.874 .510 .084]
    line(page,[left right],[h h],'Color',style.grid,'LineWidth',.8);
end
sectionHeading(page,left,.846,'A','Accuracy in each visit pair',style);
sectionHeading(page,left,.481,'B',sprintf('All five clinical visits  ·  %d patients',size(five,1)),style);
sectionHeading(page,left,.266,'C',sprintf('First three observed visits  ·  %d patients',size(three,1)),style);
drawKeys(page,session(five(:,1),1),size(three,1),style);

for c = 1:3
    top = panelAxes(fig,[col(c) .567 width .225],conditions{c},true,c==1,style);
    set(top,'XLim',[-.48 3.50],'YLim',[-3.5 115.3],'XTick',[], ...
        'YTick',[0 25 50 75 100]);
    for w = 1:4
        idx = pair(pair(:,1)==w,2:3);
        vals = [accuracy(idx(:,1),c),accuracy(idx(:,2),c)];
        drawPair(top,w,vals,stats(3*(w-1)+c,:),style);
    end

    mid = panelAxes(fig,[col(c) .324 width .122],conditions{c},false,c==1,style);
    set(mid,'XLim',[.8 5.2],'YLim',[-4.8 104.8],'YTick',[0 50 100], ...
        'XTick',1:5,'XTickLabel',{'D1','D2','D3','D4','D5'});
    y = reshape(accuracy(five(:),c),size(five));
    for k = 1:size(y,1)
        x = (1:5)+(k-(size(y,1)+1)/2)*.035;
        plot(mid,x,y(k,:),'-','Color',style.five(k,:),'LineWidth',1.65, ...
            'Marker',style.marker{k},'MarkerSize',5.0,'MarkerFaceColor',style.five(k,:), ...
            'MarkerEdgeColor','white');
    end

    bottom = panelAxes(fig,[col(c) .113 width .122],conditions{c},false,c==1,style);
    set(bottom,'XLim',[.8 3.2],'YLim',[-4.8 104.8],'YTick',[0 50 100], ...
        'XTick',1:3,'XTickLabel',{'First','Second','Third'});
    y = reshape(accuracy(three(:),c),size(three));
    offsets = linspace(-.08,.08,size(y,1));
    for k = 1:size(y,1)
        plot(bottom,(1:3)+offsets(k),y(k,:),'-o','LineWidth',.72,'MarkerSize',2.8, ...
            'Color',style.light,'MarkerFaceColor',style.light,'MarkerEdgeColor','none');
    end
    plot(bottom,1:3,mean(y,1),'-o','Color',style.dark,'LineWidth',2.9, ...
        'MarkerSize',6,'MarkerFaceColor',style.dark,'MarkerEdgeColor','white');
end

notes = {
    'Whiskers show pointwise 95% participant-bootstrap intervals. Brackets show two-sided exact paired sign-flip tests, Holm-adjusted across 4 pairs × 3 conditions.'
    '† Four COGTRN patients contribute the same pre/post dates to the days 1–2 and 3–4 folders. The four pair samples overlap.'
    'Panel C includes the four patients in B. Each patient contributes the first three distinct testing dates. Four first visits have no assigned clinical day.'
};
for k = 1:numel(notes)
    pageText(page,left,.067-(k-1)*.0195,notes{k},10.1,'normal',style.sub,style.font);
end
drawnow;
if strlength(string(outputDir)) > 0
    outputDir = char(outputDir);
    if ~isfolder(outputDir)
        [ok,msg] = mkdir(outputDir);
        assert(ok,'Could not create the output directory: %s',msg);
    end
    stem = fullfile(outputDir,'MB_paired_accuracy');
    savefig(fig,[stem '.fig']);
    if verLessThan('matlab','9.11')
        vectorOption = '-painters';
    else
        vectorOption = '-vector';
    end
    print(fig,[stem '.pdf'],'-dpdf',vectorOption);
    print(fig,[stem '.png'],'-dpng','-r300');
    fprintf('Saved MB_paired_accuracy.fig, .pdf and .png in %s\n',outputDir);
end
end

function stats = pairedStatistics(pair, subjects, correct, accuracy, conditions, S)
% Use the same patient indices for both visits and all three conditions.
names = {'N','EarlierMean','LaterMean','EarlierLow','EarlierHigh','LaterLow', ...
    'LaterHigh','ChangePP','PRaw','PHolm'};
assert(isequal(names(:),S.previewStatisticNames(:)), 'Incorrect statistics column order.');
num = zeros(12,numel(names));
expectedN = [21 16 22 19];
for w = 1:4
    idx = pair(pair(:,1)==w,2:3);
    n = size(idx,1);
    assert(n==expectedN(w) && all(diff(subjects(idx(:,1)))>0), ...
        'Bootstrap rows must follow the original within-pair ordering.');
    draw = S.bootRows{w};
    assert(isequal(size(draw),[n 50000]) && min(draw(:))>=1 && max(draw(:))<=n, ...
        'Unexpected bootstrap indices.');
    for c = 1:3
        a = accuracy(idx(:,1),c);
        b = accuracy(idx(:,2),c);
        cia = percentile95(mean(a(draw),1));
        cib = percentile95(mean(b(draw),1));
        d = correct(idx(:,2),c)-correct(idx(:,1),c);
        k = 3*(w-1)+c;
        num(k,1:9) = [n mean(a) mean(b) cia cib mean(b-a) exactSignFlip(d)];
    end
end
num(:,10) = holmAdjust(num(:,9));
assert(max(abs(num(:)-S.previewStatistics(:))) < 1e-9, ...
    'Recomputed means, confidence intervals or tests differ from the selected figure.');
stats = array2table(num,'VariableNames',names);
stats = [table(repelem((1:4)',3),repmat(conditions,4,1), ...
    'VariableNames',{'EarlierDay','Condition'}), stats];
end

function ci = percentile95(drawMeans)
% Linear sample quantiles at 1 + (B-1)*p (same convention as the preview).
x = sort(drawMeans(:));
pos = 1+(numel(x)-1)*[.025;.975];
lo = floor(pos);
ci = (x(lo)+(pos-lo).*(x(ceil(pos))-x(lo))).';
end

function p = exactSignFlip(changes)
% Integer correct-count differences share a common denominator per condition.
% Sum the probability of every sign pattern at least as extreme as observed.
radius = sum(abs(changes));
mass = zeros(1,2*radius+1);
mass(radius+1) = 1;
for k = 1:numel(changes)
    step = abs(changes(k));
    if step==0
        continue
    end
    next = zeros(size(mass));
    next(1+step:end) = mass(1:end-step)/2;
    next(1:end-step) = next(1:end-step) + mass(1+step:end)/2;
    mass = next;
end
p = sum(mass(abs(-radius:radius)>=abs(sum(changes))));
end

function adj = holmAdjust(p)
[ordered,ix] = sort(p(:));
m = numel(p);
adj = zeros(m,1);
adj(ix) = min(1,cummax((m:-1:1)'.*ordered));
end

function [five, three] = trajectoryRows(session)
% session columns: anonymous participant index, sortable visit order, numbered day (NaN if unassigned).
ids = unique(session(:,1));
five = zeros(0,5);
three = zeros(0,3);
for k = 1:numel(ids)
    rows = find(session(:,1)==ids(k));
    [~,ord] = sort(session(rows,2));
    rows = rows(ord);
    numbered = rows(~isnan(session(rows,3)));
    if isequal(session(numbered,3),(1:5)')
        five(end+1,:) = numbered.'; %#ok<AGROW>
    end
    if numel(rows)>=3
        three(end+1,:) = rows(1:3).'; %#ok<AGROW>
    end
end
end

function ax = panelAxes(fig, pos, cond, large, showYLabel, s)
ax = axes('Parent',fig,'Units','normalized','Position',pos, ...
    'FontName',s.font,'FontSize',10.1,'Box','off','Color','white','LineWidth',.65, ...
    'XColor',s.sub,'YColor',s.sub,'TickLength',[0 0],'TickLabelInterpreter','none', ...
    'YGrid','on','XGrid','off','GridColor',s.grid,'GridAlpha',1,'Layer','bottom');
hold(ax,'on');
if large
    fontSize = 14.2; textHeight = 1.031; color = s.ink;
else
    fontSize = 9.6; textHeight = 1.015; color = s.sub;
end
text(ax,0,textHeight,cond,'Units','normalized','FontName',s.font,'FontSize',fontSize, ...
    'FontWeight','bold','Color',color,'VerticalAlignment','bottom', ...
    'HorizontalAlignment','left','Interpreter','none','Clipping','off');
if showYLabel
    ylabel(ax,'Accuracy (%)','FontName',s.font,'FontSize',11,'Color',s.sub);
end
end

function drawPair(ax,w,vals,stat,s)
x = w-1+[-.194 .194];
mu = [stat.EarlierMean stat.LaterMean];
lo = [stat.EarlierLow stat.LaterLow];
hi = [stat.EarlierHigh stat.LaterHigh];
for v = 1:2
    patch(ax,x(v)+[-.16 .16 .16 -.16],[0 0 mu(v) mu(v)],s.face(v,:), ...
        'EdgeColor',s.dot,'LineWidth',.92);
end
xa = x(1)+spreadTies(vals(:,1));
xb = x(2)+spreadTies(vals(:,2));
plot(ax,[xa xb].',vals.','-','Color',[169 198 216]/255,'LineWidth',.60);
scatter(ax,xa,vals(:,1),12.3,'o','MarkerFaceColor','white', ...
    'MarkerEdgeColor',s.blue,'LineWidth',.70);
scatter(ax,xb,vals(:,2),12.3,'o','MarkerFaceColor',s.blue, ...
    'MarkerEdgeColor','white','LineWidth',.38);
for v = 1:2
    line(ax,[x(v) x(v)],[lo(v) hi(v)],'Color',s.ink,'LineWidth',1.3);
    for endpoint = [lo(v) hi(v)]
        line(ax,x(v)+[-.043 .043],[endpoint endpoint],'Color',s.ink,'LineWidth',1.2);
    end
    line(ax,x(v)+[-.085 .085],[mu(v) mu(v)],'Color',s.ink,'LineWidth',1.6);
end
base = 107.3;
line(ax,x([1 1 2 2]),base+[-1.6 0 0 -1.6],'Color',s.sub,'LineWidth',.9);
text(ax,mean(x),base+1.55,pLabel(stat.PHolm),'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom','Interpreter','none','FontName',s.font,'FontSize',8.8,'Color',s.ink);
dagger = '';
if w==1 || w==3
    dagger = '†';
end
% Place the two label lines explicitly to preserve their alignment on export.
labels = {sprintf('Days %d–%d%s',w,w+1,dagger), sprintf('n = %d',stat.N)};
labelY = [-5.6 -12.3];
for k = 1:2
    text(ax,w-1,labelY(k),labels{k},'HorizontalAlignment','center','VerticalAlignment','top', ...
        'FontName',s.font,'FontSize',9.5,'Color',s.sub,'Interpreter','none','Clipping','off');
end
end

function offset = spreadTies(values)
% Spread only tied X coordinates. Every recorded Y value is preserved.
offset = zeros(size(values));
u = unique(values);
for k = 1:numel(u)
    rows = find(values==u(k));
    if numel(rows)>1
        span = min(.119,.022*(numel(rows)-1));
        offset(rows) = linspace(-span,span,numel(rows)).';
    end
end
end

function label = pLabel(p)
if p==1
    label = 'p > 0.05';
    return
elseif p<.001
    label = 'p < 0.001';
else
    label = sprintf('p = %.3f',p);
end
if p<.01
    label = [label ' **'];
elseif p<.05
    label = [label ' *'];
end
end

function sectionHeading(page,left,y,letter,titleText,s)
pageText(page,left,y,letter,12.4,'bold',s.blue,s.font);
pageText(page,left+.025,y,titleText,15,'bold',s.ink,s.font);
end

function pageText(page,x,y,str,sz,weight,color,font,align)
if nargin<9
    align = 'left';
end
text(page,x,y,str,'FontName',font,'FontSize',sz,'FontWeight',weight, ...
    'Color',color,'HorizontalAlignment',align,'VerticalAlignment','middle', ...
    'Interpreter','none','Clipping','off');
end

function drawKeys(page, ids, nThree, s)
y = .846;
x = [.640 .740 .826 .902];
for v = 1:2
    fill = 'white';
    if v==2
        fill = s.blue;
    end
    line(page,x(v),y,'LineStyle','none','Marker','o','MarkerEdgeColor',s.blue, ...
        'MarkerFaceColor',fill,'MarkerSize',5.1);
end
patch(page,x(3)+[-.007 .007 .007 -.007],y+[-.0038 -.0038 .0038 .0038], ...
    [209 227 238]/255,'EdgeColor',s.blue,'LineWidth',.8);
line(page,x(4)+[-.010 .010],[y y],'Color',s.ink,'LineWidth',1.3);
line(page,[x(4) x(4)],y+[-.004 .004],'Color',s.ink,'LineWidth',1.3);
labels = {'Earlier visit','Later visit','Mean','95% CI'};
for k = 1:numel(x)
    pageText(page,x(k)+.013,y,labels{k},10.4,'normal',s.ink,s.font);
end
for k = 1:numel(ids)
    x0 = .692+(k-1)*.076;
    y = .481;
    line(page,x0+[-.009 .009],[y y],'Color',s.five(k,:),'LineWidth',1.6);
    line(page,x0,y,'LineStyle','none','Marker',s.marker{k},'MarkerSize',5.5, ...
        'MarkerEdgeColor',s.five(k,:),'MarkerFaceColor',s.five(k,:));
    pageText(page,x0+.012,y,char('A'+k-1),10.4,'normal',s.ink,s.font);
end
y = .266;
line(page,[.795 .817],[y y],'Color',s.light,'LineWidth',1.2);
pageText(page,.822,y,'Patient',10.4,'normal',s.ink,s.font);
line(page,[.893 .915],[y y],'Color',s.dark,'LineWidth',2.5);
line(page,.904,y,'LineStyle','none','Marker','o','MarkerSize',5, ...
    'MarkerFaceColor',s.dark,'MarkerEdgeColor',s.dark);
pageText(page,.920,y,sprintf('Mean of %d',nThree),10.4,'normal',s.ink,s.font);
end
